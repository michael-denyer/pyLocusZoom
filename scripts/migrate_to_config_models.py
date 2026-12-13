"""Rewrite plot calls from flat keywords to the config models.

Rewrites known pyLocusZoom ``plot`` and ``plot_stacked`` calls whose keywords include
``chrom`` so that each option is passed inside the model that declares it,
every Manhattan and Miami call so that the column names and chromosome
order are passed as a ``GenomeWideConfig``, and every ``plot_coloc`` call so
that its column, lead, colouring, annotation and figure-size options are
passed as a ``ColocConfig`` (the thresholds and title stay keywords). Every ``PanelInputs`` call, the
rewritten ones and 4.x ones alike, passes each optional panel's options as
the 5.0 nested model (``eqtl_df=df, eqtl_gene=g`` becomes
``eqtl=EqtlInput(data=df, gene=g)``). Files are edited in place and the
needed names are imported before the rewritten calls. Run ``ruff check --fix`` and
``ruff format`` afterwards.

Usage:
    uv run --with libcst python scripts/migrate_to_config_models.py PATH...

A ``.ipynb`` path is rewritten cell by cell without re-executing it, and a
``.md`` path has each ``python`` fenced block rewritten in place. Unresolved
receivers are reported and skipped. A conflicting destination aborts the
entire batch before any file is replaced.
"""

import ast
import re
import shutil
import subprocess
import sys
import tempfile
from collections.abc import Mapping
from contextlib import ExitStack
from pathlib import Path

import libcst as cst
from libcst.helpers import get_full_name_for_node
from libcst.metadata import (
    ExpressionContext,
    ExpressionContextProvider,
    ImportAssignment,
    MetadataWrapper,
    ParentNodeProvider,
    PositionProvider,
    ScopeProvider,
)

GROUPS = {
    "columns": ("ColumnConfig", ("chrom_col", "pos_col", "p_col", "rs_col")),
    "display": (
        "DisplayConfig",
        ("snp_labels", "label_top_n", "show_recombination", "auto_genes", "figsize"),
    ),
    "ld": ("LDConfig", ("lead_pos", "ld_reference_file", "ld_col")),
    "panels": (
        "PanelInputs",
        (
            "genes_df",
            "exons_df",
            "recomb_df",
            "eqtl_df",
            "eqtl_gene",
            "eqtl_threshold",
            "finemapping_df",
            "finemapping_cs_col",
            "ld_heatmap_df",
            "ld_heatmap_snp_ids",
            "ld_heatmap_height",
            "ld_heatmap_metric",
        ),
    ),
}
# 4.x flat PanelInputs fields, by the 5.0 field and model they move into.
PANEL_INPUTS = {
    "eqtl": (
        "EqtlInput",
        {"eqtl_df": "data", "eqtl_gene": "gene", "eqtl_threshold": "threshold"},
    ),
    "finemapping": (
        "FinemappingInput",
        {"finemapping_df": "data", "finemapping_cs_col": "cs_col"},
    ),
    "ld_heatmap": (
        "LDHeatmapInput",
        {
            "ld_heatmap_df": "matrix",
            "ld_heatmap_snp_ids": "snp_ids",
            "ld_heatmap_height": "height",
            "ld_heatmap_metric": "metric",
        },
    ),
}
GENOMEWIDE = ("chrom_col", "pos_col", "p_col", "custom_chrom_order")
GENOMEWIDE_METHODS = {
    "plot_manhattan",
    "plot_qq",
    "plot_manhattan_stacked",
    "plot_manhattan_qq",
    "plot_manhattan_qq_stacked",
    "plot_miami",
}
COLOC = (
    "chrom_col",
    "pos_col",
    "gwas_p_col",
    "eqtl_p_col",
    "rs_col",
    "ld_col",
    "lead_snp",
    "show_correlation",
    "color_by_effect",
    "gwas_effect_col",
    "eqtl_effect_col",
    "h4_posterior",
    "figsize",
)


def _keywords(call: cst.Call) -> set:
    return {a.keyword.value for a in call.args if a.keyword is not None}


def _nested(name: str, model: str, args: list) -> cst.Arg:
    inner = [a.with_changes(comma=cst.MaybeSentinel.DEFAULT) for a in args]
    return cst.Arg(
        keyword=cst.Name(name),
        value=cst.Call(func=cst.Name(model), args=inner),
        equal=cst.AssignEqual(cst.SimpleWhitespace(""), cst.SimpleWhitespace("")),
    )


def _owners(groups: dict) -> dict:
    """Index old keyword names by destination, model and inner keyword."""
    return {
        old: (field, model, keys[old] if isinstance(keys, dict) else old)
        for field, (model, keys) in groups.items()
        for old in keys
    }


_REGIONAL = _owners(GROUPS)
_PANELS = _owners(PANEL_INPUTS)
_GENOMEWIDE = _owners({"config": ("GenomeWideConfig", GENOMEWIDE)})
_COLOC = _owners({"config": ("ColocConfig", COLOC)})


def _direct_binding(
    statement: cst.CSTNode, parents: Mapping[cst.CSTNode, cst.CSTNode]
) -> bool:
    """Only trust statements directly in a scope, never a conditional suite."""
    owner = parents[statement]
    if isinstance(owner, cst.SimpleStatementLine):
        owner = parents[owner]
    if isinstance(owner, (cst.IndentedBlock, cst.SimpleStatementSuite)):
        owner = parents[owner]
    return isinstance(owner, (cst.Module, cst.FunctionDef, cst.ClassDef))


class _Bindings:
    """Track only bindings established so far, independently in each lexical scope."""

    def __init__(
        self, wrapper: MetadataWrapper, previous: dict[str, str], *, notebook: bool
    ):
        self.notebook = notebook
        self.parents = wrapper.resolve(ParentNodeProvider)
        self.scopes = wrapper.resolve(ScopeProvider)
        self.contexts = wrapper.resolve(ExpressionContextProvider)
        self.module = self.scopes[wrapper.module]
        # Only the module namespace survives into the next notebook cell.
        self.names = {scope: {} for scope in set(self.scopes.values())}
        self.names[self.module] = previous
        self.invalidations = {}
        self.indirect_writes: set[str | None] = set()
        self.imports = {}
        for scope in self.names:
            for binding in scope.assignments:
                node = binding.node
                self._forget_at(node, binding.name, scope)
                if (
                    isinstance(binding, ImportAssignment)
                    and self.scopes.get(node) is scope
                    and _direct_binding(node, self.parents)
                ):
                    matches = binding.get_qualified_names_for(binding.name)
                    if len(matches) == 1:
                        self.imports.setdefault(node, {})[binding.name] = next(
                            iter(matches)
                        ).name

        # ScopeProvider omits some writes, including pattern captures. Dynamic
        # namespace changes cannot be narrowed to a particular name.
        for node, parent in self.parents.items():
            if isinstance(node, cst.ImportStar) or (
                isinstance(node, cst.Call)
                and isinstance(node.func, cst.Name)
                and node.func.value in {"exec", "eval", "globals", "locals", "vars"}
            ):
                self._forget_at(node)
            elif isinstance(node, cst.Attribute) and self.contexts.get(node) in (
                ExpressionContext.STORE,
                ExpressionContext.DEL,
            ):
                root = (get_full_name_for_node(node) or "").partition(".")[0]
                if root:
                    self._forget_at(node, root)
            elif isinstance(node, cst.Name) and (
                self.contexts.get(node) == ExpressionContext.DEL
                or (isinstance(parent, cst.NamedExpr) and parent.target is node)
                or isinstance(parent, (cst.MatchAs, cst.MatchStar))
                or (isinstance(parent, cst.MatchMapping) and parent.rest is node)
            ):
                self._forget_at(node, node.value)

    def _forget_at(
        self, node: cst.CSTNode, name: str | None = None, scope=None
    ) -> None:
        """Invalidate a write here and at entry to every enclosing loop.

        The next iteration can observe a write even before the first line of
        the loop body. Unknown scopes or names invalidate all possible targets.
        """
        if scope is None:
            self.indirect_writes.add(name)
        self.invalidations.setdefault(node, set()).add((scope, name))
        parent = self.parents.get(node)
        while parent is not None:
            if isinstance(parent, (cst.For, cst.While)):
                self.invalidations.setdefault(parent, set()).add((scope, name))
            parent = self.parents.get(parent)

    def resolve(self, node: cst.CSTNode) -> str:
        """Look up a name or dotted attribute at this point in source order."""
        if not isinstance(node, (cst.Name, cst.Attribute)):
            return ""
        root, dot, rest = (get_full_name_for_node(node) or "").partition(".")
        scope = self.scopes.get(node)
        if scope is None or not root:
            return ""
        declarations = scope[root]
        owners = {item.scope for item in declarations}
        if len(owners) > 1:
            return ""
        owner = next(iter(owners), self.module)
        # A closure reads outer names when called, possibly after rebinding.
        # Check the whole unit for writes missing from ScopeProvider. A later
        # notebook cell can also change a global before the function runs.
        if owner is not scope and (
            (self.notebook and owner is self.module)
            or None in self.indirect_writes
            or root in self.indirect_writes
            or len(declarations) != 1
            or not isinstance(next(iter(declarations)), ImportAssignment)
        ):
            return ""
        known = self.names.get(owner, {}).get(root)
        return known + dot + rest if known else ""

    def observe(self, node: cst.CSTNode) -> None:
        """Invalidate writes as they occur. A later import cannot prove an earlier call."""
        for owner, name in self.invalidations.get(node, ()):
            tables = self.names.values() if owner is None else (self.names[owner],)
            for table in tables:
                if name is None:
                    table.clear()
                else:
                    table.pop(name, None)
        if node in self.imports:
            self.names[self.scopes[node]].update(self.imports[node])

    def constructor(self, node: cst.CSTNode) -> str:
        return self.resolve(node.func if isinstance(node, cst.Call) else node)

    def assign(self, statement: cst.Assign) -> None:
        if not _direct_binding(statement, self.parents):
            return
        origin = self.constructor(statement.value)
        if origin:
            for item in statement.targets:
                if isinstance(item.target, cst.Name):
                    scope = self.scopes[item.target]
                    self.names[scope][item.target.value] = origin


class Rewriter(cst.CSTTransformer):
    """Regroup calls only when the current bindings establish their owner."""

    METADATA_DEPENDENCIES = (PositionProvider,)

    def __init__(self, location: str, bindings: _Bindings, reserved: set[str]) -> None:
        self.location = location
        self.bindings = bindings
        self.reserved = reserved
        self.needed: set[str] = set()

    def on_visit(self, node: cst.CSTNode) -> bool:
        self.bindings.observe(node)
        return super().on_visit(node)

    def _helper(self, model: str) -> str:
        """Use one collision-free spelling in the import and every nested call."""
        if model not in self.reserved:
            self.needed.add(model)
            return model
        alias = f"_pylz_{model}"
        while alias in self.reserved:
            alias += "_"
        self.needed.add(f"{model} as {alias}")
        return alias

    def leave_Assign(self, original: cst.Assign, updated: cst.Assign) -> cst.Assign:
        self.bindings.assign(original)
        return updated

    def leave_Call(self, original: cst.Call, updated: cst.Call) -> cst.Call:
        func = original.func
        if not isinstance(func, (cst.Name, cst.Attribute)):
            return updated
        qualified = self.bindings.resolve(func)
        name = func.value if isinstance(func, cst.Name) else func.attr.value
        if qualified == "pylocuszoom.PanelInputs" or name == "PanelInputs":
            owners, known = _PANELS, qualified == "pylocuszoom.PanelInputs"
        elif isinstance(func, cst.Attribute):
            receiver = self.bindings.constructor(func.value)
            if name in ("plot", "plot_stacked") and "chrom" in _keywords(updated):
                owners, known = _REGIONAL, receiver == "pylocuszoom.LocusZoomPlotter"
            elif name in GENOMEWIDE_METHODS:
                model = "MiamiPlotter" if name == "plot_miami" else "ManhattanPlotter"
                owners, known = _GENOMEWIDE, receiver == f"pylocuszoom.{model}"
            elif name == "plot_coloc":
                owners, known = _COLOC, receiver == "pylocuszoom.ColocPlotter"
            else:
                return updated
        else:
            return updated
        if not _keywords(updated).intersection(owners):
            return updated
        start = self.get_metadata(PositionProvider, original).start
        location = f"{self.location}:{start.line}:{start.column + 1}"
        return self._regroup(
            updated, owners, location, unresolved=None if known else name
        )

    def _regroup(
        self,
        call: cst.Call,
        owners: dict,
        location: str,
        *,
        unresolved: str | None = None,
    ) -> cst.Call:
        kept = []
        moved: dict[tuple[str, str], list[cst.Arg]] = {}
        present = _keywords(call)
        for arg in call.args:
            key = arg.keyword.value if arg.keyword is not None else None
            if key not in owners:
                kept.append(arg)
                continue
            field, model, inner = owners[key]
            if field in present:
                raise ValueError(
                    f"{location}: {key} conflicts with existing {field}= argument"
                )
            moved.setdefault((field, model), []).append(
                arg.with_changes(keyword=cst.Name(inner))
            )
        if unresolved is not None:
            print(f"{location}: skipped unresolved {unresolved} call", file=sys.stderr)
            return call
        for (field, model), args in moved.items():
            nested = _nested(field, self._helper(model), args)
            if model == "PanelInputs":
                nested = nested.with_changes(
                    value=self._regroup(nested.value, _PANELS, location)
                )
            kept.append(nested)
        return call.with_changes(
            args=[a.with_changes(comma=cst.MaybeSentinel.DEFAULT) for a in kept]
        )


def _import_preamble_end(module: cst.Module) -> tuple[int, int]:
    """Find the insertion point after a docstring and leading imports."""
    for index, line in enumerate(module.body):
        if not isinstance(line, cst.SimpleStatementLine):
            return index, 0
        start = int(index == 0 and module.get_docstring() is not None)
        for offset, stmt in enumerate(line.body[start:], start):
            if not isinstance(stmt, (cst.Import, cst.ImportFrom)):
                return index, offset
    return len(module.body), 0


def _add_import(module: cst.Module, names: set[str]) -> cst.Module:
    line_index, offset = _import_preamble_end(module)
    line = cst.parse_statement(f"from pylocuszoom import {', '.join(sorted(names))}\n")
    body = list(module.body)
    if offset:
        # A semicolon-separated line can contain both a future import and
        # the call that needs a new import. Insert between the two statements.
        mixed = body[line_index]
        assert isinstance(mixed, cst.SimpleStatementLine)
        assert isinstance(line, cst.SimpleStatementLine)
        body[line_index] = mixed.with_changes(
            body=[*mixed.body[:offset], *line.body, *mixed.body[offset:]]
        )
    else:
        body.insert(line_index, line)
    return module.with_changes(body=body)


def _identifiers(source: str) -> set[str]:
    """Include spellings even in opaque cells which may still bind Python names."""
    return set(re.findall(r"\w+", source))


def _rewrite_unit(
    source: str,
    location: str,
    bindings: dict[str, str],
    *,
    block: bool = False,
    notebook_names: set[str] | None = None,
) -> str:
    """Plan one complete Python unit and verify its final, importable syntax."""
    notebook = notebook_names is not None
    try:
        wrapper = MetadataWrapper(cst.parse_module(source))
    except cst.ParserSyntaxError as exc:
        if block or notebook:
            # Unknown code can rebind any name. A display-only magic on its
            # own is safe, but Python following that magic may change names.
            if notebook and not all(
                not line.strip()
                or line.lstrip().startswith("#")
                or line.strip() == "%matplotlib inline"
                for line in source.splitlines()
            ):
                bindings.clear()
            return source
        raise ValueError(f"{location}: {exc}") from exc
    reserved = notebook_names if notebook_names is not None else _identifiers(source)
    rewriter = Rewriter(
        location, _Bindings(wrapper, bindings, notebook=notebook), reserved
    )
    module = wrapper.visit(rewriter)
    if not rewriter.needed:
        return source
    result = _add_import(module, rewriter.needed).code
    if block:
        result = _format(result)
    flags = ast.PyCF_ALLOW_TOP_LEVEL_AWAIT if notebook else 0
    compile(result, location, "exec", flags=flags, dont_inherit=True)
    return result


def _notebook(source: str, path: Path) -> str:
    import nbformat

    nb = nbformat.reads(source, as_version=nbformat.NO_CONVERT)
    nbformat.validate(nb, version=4)
    changed = False
    bindings: dict[str, str] = {}
    reserved = {
        name
        for cell in nb.cells
        if cell.cell_type == "code"
        for name in _identifiers(cell.source)
    }
    for index, cell in enumerate(nb.cells, 1):
        if cell.cell_type == "code":
            result = _rewrite_unit(
                cell.source, f"{path} cell {index}", bindings, notebook_names=reserved
            )
            if cell.source != result:
                cell.source = result
                changed = True
    if not changed:
        return source
    nbformat.validate(nb, version=4)
    return nbformat.writes(nb, version=nbformat.NO_CONVERT)


def _format(source: str) -> str:
    """Sort the imports and format a rewritten block the way ruff would a file."""
    sorted_imports = subprocess.run(
        [
            "ruff",
            "check",
            "--fix",
            "--select",
            "I",
            "--stdin-filename",
            "block.py",
            "-",
        ],
        input=source,
        capture_output=True,
        text=True,
        check=False,
    ).stdout
    return subprocess.run(
        ["ruff", "format", "--stdin-filename", "block.py", "-"],
        input=sorted_imports or source,
        capture_output=True,
        text=True,
        check=True,
    ).stdout


def _markdown(source: str, path: Path) -> str:
    def rewrite_block(match: re.Match) -> str:
        code = match.group(1)
        line = source.count("\n", 0, match.start()) + 2
        rewritten = _rewrite_unit(code, f"{path} block at line {line}", {}, block=True)
        return "```python\n" + rewritten + "```"

    return re.sub(r"```python\n(.*?)```", rewrite_block, source, flags=re.S)


def _plan(path: Path) -> str | None:
    source = path.read_bytes().decode("utf-8")
    if path.suffix == ".ipynb":
        result = _notebook(source, path)
    elif path.suffix == ".md":
        result = _markdown(source, path)
    else:
        result = _rewrite_unit(source, str(path), {})
    return result if result != source else None


def migrate(paths: list[Path]) -> None:
    """Plan every change before staging, then replace each file atomically."""
    plans = {path: _plan(path) for path in dict.fromkeys(paths)}
    staged = {}
    with ExitStack() as cleanup:
        for path, result in plans.items():
            if result is None:
                continue
            with tempfile.NamedTemporaryFile(dir=path.parent, delete=False) as stream:
                temp = Path(stream.name)
                cleanup.callback(temp.unlink, missing_ok=True)
                stream.write(result.encode("utf-8"))
            shutil.copymode(path, temp)
            staged[path] = temp
        for path, temp in staged.items():
            try:
                temp.replace(path)
            except OSError as exc:
                raise OSError(f"Could not replace {path}: {exc}") from exc
            print(f"rewrote {path}")


def rewrite_py(path: Path) -> None:
    migrate([path])


def rewrite_notebook(path: Path) -> None:
    migrate([path])


def rewrite_markdown(path: Path) -> None:
    migrate([path])


if __name__ == "__main__":
    try:
        migrate([Path(arg) for arg in sys.argv[1:]])
    except (OSError, SyntaxError, ValueError, subprocess.CalledProcessError) as error:
        sys.exit(str(error))
