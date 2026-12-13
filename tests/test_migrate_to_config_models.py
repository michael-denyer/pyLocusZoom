"""Migrate configuration calls without leaving unresolved names or partial edits."""

import subprocess
import sys
from pathlib import Path

import nbformat
import pandas as pd
import pytest

from scripts.migrate_to_config_models import migrate, rewrite_notebook, rewrite_py


def test_failed_replacement_names_the_path_and_removes_staging_files(
    tmp_path, monkeypatch
):
    path = tmp_path / "analysis.py"
    path.write_text("import pylocuszoom as pl\npl.PanelInputs(eqtl_df=frame)\n")
    original = path.read_bytes()

    def fail_replace(temp, target):
        assert temp.parent == target.parent
        raise PermissionError("read-only directory")

    monkeypatch.setattr(Path, "replace", fail_replace)
    with pytest.raises(OSError, match="analysis.py.*read-only"):
        migrate([path])
    assert path.read_bytes() == original
    assert list(tmp_path.iterdir()) == [path]


@pytest.mark.parametrize(
    "prefix", ["def run(pylocuszoom):\n    ", "pylocuszoom = other\n"]
)
def test_shadowed_package_name_is_not_an_import(tmp_path, prefix):
    path = tmp_path / "shadowed.py"
    path.write_text(prefix + "pylocuszoom.PanelInputs(eqtl_df=frame)\n")
    before = path.read_bytes()
    rewrite_py(path)
    assert path.read_bytes() == before


@pytest.mark.parametrize(
    "rebind",
    [
        "p: Other = Other()\n",
        "for p in others:\n    ",
        "if condition:\n    p = Other()\n",
        "if condition:\n    p = pl.LocusZoomPlotter()\n",
    ],
)
def test_rebound_receiver_is_uncertain(tmp_path, capsys, rebind):
    path = tmp_path / "ambiguous.py"
    path.write_text(
        "import pylocuszoom as pl\np = pl.LocusZoomPlotter()\n"
        + rebind
        + "p.plot(data, chrom=1, figsize=(4, 4))\n"
    )
    original = path.read_bytes()
    migrate([path])
    assert path.read_bytes() == original
    assert "skipped unresolved plot" in capsys.readouterr().err


@pytest.mark.parametrize(
    "initial,uncertain",
    [
        ("p = pl.LocusZoomPlotter()", "%matplotlib inline\np = Other()"),
        ("p = pl.LocusZoomPlotter()", "%run other_plotter.py"),
        ("p = pl.LocusZoomPlotter()", "%%capture\np = Other()"),
        ("p = Other()", "if flag:\n    p = pl.LocusZoomPlotter()"),
        ("p = Other()", "for item in items:\n    p = pl.LocusZoomPlotter()"),
        ("p = Other()", "if flag: p = pl.LocusZoomPlotter()"),
        ("pl = other", "if flag: import pylocuszoom as pl\np = pl.LocusZoomPlotter()"),
        ("p = pl.LocusZoomPlotter()", "match items:\n    case [p]: pass"),
        ("p = pl.LocusZoomPlotter()", "match items:\n    case [*p]: pass"),
        ("p = pl.LocusZoomPlotter()", "match items:\n    case {**p}: pass"),
        ("p = pl.LocusZoomPlotter()", "from elsewhere import *"),
        ("p = pl.LocusZoomPlotter()", "del p"),
        ("p = pl.LocusZoomPlotter()", "globals().update(p=Other())"),
        ("p = pl.LocusZoomPlotter()", "[(p := Other()) for _ in items]"),
        ("p = Other()", "def reset():\n    global p\n    p = pl.LocusZoomPlotter()"),
    ],
)
def test_notebook_migrates_only_definite_plotters(tmp_path, capsys, initial, uncertain):
    path = tmp_path / "bindings.ipynb"
    call = "p.plot(data, chrom=1, figsize=(2,3))"
    sources = [
        "import pylocuszoom as pl\n" + initial,
        uncertain,
        call,
        "import pylocuszoom as pl\np = pl.LocusZoomPlotter()",
        call,
    ]
    nbformat.write(
        nbformat.v4.new_notebook(cells=[nbformat.v4.new_code_cell(s) for s in sources]),
        path,
    )
    rewrite_notebook(path)
    cells = nbformat.read(path, as_version=4).cells
    assert [cell.source for cell in cells[:3]] == sources[:3]
    assert "cell 3:1:1: skipped unresolved plot" in capsys.readouterr().err
    assert "display=DisplayConfig(" in cells[4].source
    first = path.read_bytes()
    rewrite_notebook(path)
    assert path.read_bytes() == first


@pytest.mark.parametrize("split", [True, False])
def test_migration_uses_the_binding_at_each_call_not_a_later_import(
    tmp_path, capsys, split
):
    path = tmp_path / "order.ipynb"
    call = "p.plot(data, chrom=1, figsize=(2,3))"
    lines = [
        "import other as pl",
        "p = pl.LocusZoomPlotter()",
        call,
        "import pylocuszoom as pl",
        "p = Other()",
        "p = pl.LocusZoomPlotter()",
        call,
        "match items:\n    case [p]: pass",
        call,
        "p = pl.LocusZoomPlotter()",
        call,
    ]
    sources = lines if split else [lines[0], "\n".join(lines[1:])]
    nbformat.write(
        nbformat.v4.new_notebook(cells=[nbformat.v4.new_code_cell(s) for s in sources]),
        path,
    )
    rewrite_notebook(path)
    changed = [
        line
        for cell in nbformat.read(path, as_version=4).cells
        for line in cell.source.splitlines()
        if line.startswith("p.plot")
    ]
    assert [line == call for line in changed] == [True, False, True, False]
    assert capsys.readouterr().err.count("skipped unresolved plot") == 2


@pytest.mark.parametrize(
    "body",
    [
        "def later():\n    CALL\np = Other()\nlater()",
        "later = lambda: CALL\np = Other()\nlater()",
        "for i in range(2):\n    if i: CALL\n    p = Other()",
        "while flag:\n    CALL\n    p = Other()",
        "for row in rows:\n    CALL\n    match row:\n        case [p]: pass",
        "for row in rows:\n    CALL\n    globals().update(p=Other())",
        "[(p := Other()) for _ in items]\nCALL",
    ],
)
def test_deferred_or_repeated_call_must_have_stable_receiver(tmp_path, capsys, body):
    path = tmp_path / "deferred.py"
    call = "p.plot(data, chrom=1, figsize=(2,3))"
    path.write_text(
        "import pylocuszoom as pl\np = pl.LocusZoomPlotter()\n"
        + body.replace("CALL", call)
    )
    before = path.read_bytes()
    rewrite_py(path)
    assert path.read_bytes() == before
    assert "skipped unresolved plot" in capsys.readouterr().err


@pytest.mark.parametrize(
    "change",
    [
        "match obj:\n    case [pl]: pass",
        "globals().update(pl=other)",
        "[(pl := other) for _ in items]",
        "from other import *",
        "pl.LocusZoomPlotter = Other",
    ],
)
@pytest.mark.parametrize("notebook", [False, True])
def test_later_namespace_changes_invalidate_captured_import(
    tmp_path, capsys, change, notebook
):
    definition = (
        "import pylocuszoom as pl\n"
        "def later():\n"
        "    p = pl.LocusZoomPlotter()\n"
        "    p.plot(data, chrom=1, figsize=(2,3))\n"
    )
    path = tmp_path / ("late.ipynb" if notebook else "late.py")
    if notebook:
        nbformat.write(
            nbformat.v4.new_notebook(
                cells=[
                    nbformat.v4.new_code_cell(s)
                    for s in (definition, change, "later()")
                ]
            ),
            path,
        )
    else:
        path.write_text(definition + change + "\nlater()\n")
    before = path.read_bytes()
    migrate([path])
    assert path.read_bytes() == before
    assert "skipped unresolved plot" in capsys.readouterr().err


def test_notebook_function_local_import_survives_global_rebinding(tmp_path):
    path = tmp_path / "local.ipynb"
    cells = [
        "def later():\n"
        "    import pylocuszoom as pl\n"
        "    p = pl.LocusZoomPlotter()\n"
        "    p.plot(data, chrom=1, figsize=(2,3))",
        "pl = other",
        "later()",
    ]
    nbformat.write(
        nbformat.v4.new_notebook(cells=[nbformat.v4.new_code_cell(s) for s in cells]),
        path,
    )
    migrate([path])
    assert "DisplayConfig(" in nbformat.read(path, as_version=4).cells[0].source


def test_notebook_rebinding_clears_the_previous_plotter(tmp_path, capsys):
    path = tmp_path / "mixed.ipynb"
    cells = [
        "import pylocuszoom as pl\np = pl.LocusZoomPlotter()",
        "p.plot(data, chrom=1, figsize=(4, 4))",
        "p: Other = Other()",
        "p.plot(data, chrom=1, figsize=(4, 4))",
    ]
    nbformat.write(
        nbformat.v4.new_notebook(cells=[nbformat.v4.new_code_cell(s) for s in cells]),
        path,
    )
    migrate([path])
    result = nbformat.read(path, as_version=4)
    assert "DisplayConfig(" in result.cells[1].source
    assert result.cells[3].source == cells[3]
    assert "cell 4" in capsys.readouterr().err


def test_markdown_blocks_compile_and_repeat_without_changes(tmp_path):
    path = tmp_path / "analysis.md"
    fence = "```"
    path.write_text(
        f"Example\n\n{fence}python\nimport pylocuszoom as pl\n"
        f"options = pl.PanelInputs(eqtl_df=frame)\n{fence}\n"
    )
    migrate([path])
    text = path.read_text()
    code = text.split(f"{fence}python\n")[1].split(fence)[0]
    assert "EqtlInput(data=frame)" in code
    compile(code, str(path), "exec")
    migrate([path])
    assert path.read_text() == text


@pytest.mark.parametrize(
    "source,keyword",
    [
        (
            "p = pl.LocusZoomPlotter()\np.plot(frame, chrom=1, ld=old, lead_pos=50)",
            "ld",
        ),
        ("pl.PanelInputs(eqtl=previous, eqtl_df=frame)", "eqtl"),
        ("p.plot(frame, chrom=1, ld=pl.LDConfig(ld_col='r'), lead_pos=50)", "ld"),
        ("pl.ManhattanPlotter().plot_qq(frame, config=old, p_col='p')", "config"),
        ("pl.ColocPlotter().plot_coloc(a, b, config=old, ld_col='r')", "config"),
    ],
)
def test_mixed_calls_leave_every_file_unchanged(tmp_path, source, keyword):
    first, last = tmp_path / "valid.py", tmp_path / "mixed.py"
    first.write_text("from pylocuszoom import PanelInputs\nPanelInputs(eqtl_df=f)\n")
    last.write_text(f"import pylocuszoom as pl\n{source}\n")
    originals = [p.read_bytes() for p in (first, last)]
    result = subprocess.run(
        [sys.executable, "scripts/migrate_to_config_models.py", str(first), str(last)],
        cwd=Path(__file__).resolve().parents[1],
        text=True,
        capture_output=True,
        check=False,
    )
    assert result.returncode != 0
    assert f"{last}:{source.count(chr(10)) + 2}:" in result.stderr
    assert keyword in result.stderr
    assert [p.read_bytes() for p in (first, last)] == originals


@pytest.mark.parametrize(
    "prefix", ["", "import pylocuszoom as pl\n", "from elsewhere import PanelInputs\n"]
)
def test_unrelated_plotters_are_reported_and_unchanged(tmp_path, capsys, prefix):
    path = tmp_path / "other.py"
    path.write_text(
        prefix
        + "other.plot(data, chrom=1, figsize=(4, 4))\nPanelInputs(eqtl_df=frame)\n"
    )
    original = path.read_bytes()
    rewrite_py(path)
    assert path.read_bytes() == original
    assert str(path) in capsys.readouterr().err


def test_assigned_plotter_and_aliased_panel_migrate_once(tmp_path):
    path = tmp_path / "plots.py"
    path.write_text(
        "from pylocuszoom import PanelInputs as Inputs, LocusZoomPlotter as Regional\n"
        "p = Regional()\n"
        "p.plot(frame, chrom=1, start=1, end=80, lead_pos=5, eqtl_df=frame)\n"
        "opts = Inputs(eqtl_df=frame)\n"
        "def unrelated(p):\n    p.plot(data, chrom=1, figsize=(4, 4))\n"
    )
    path.chmod(0o750)
    rewrite_py(path)
    rewritten = path.read_text()
    compile(rewritten, str(path), "exec")
    assert "ld=LDConfig(lead_pos=5)" in rewritten
    assert rewritten.count("eqtl=EqtlInput(data=frame)") == 2
    assert "p.plot(data, chrom=1, figsize=(4, 4))" in rewritten
    assert path.stat().st_mode & 0o777 == 0o750
    rewrite_py(path)
    assert path.read_text() == rewritten


def test_generated_helper_cannot_be_shadowed_by_function_parameter(tmp_path):
    path = tmp_path / "helpers.py"
    path.write_text(
        "import pylocuszoom as pl\n"
        "def load(EqtlInput, frame):\n"
        "    return pl.PanelInputs(eqtl_df=frame), EqtlInput\n"
    )
    rewrite_py(path)
    namespace = {}
    exec(compile(path.read_text(), str(path), "exec"), namespace)
    frame = pd.DataFrame({"pos": [10]})
    options, original = namespace["load"](7, frame)
    assert options.eqtl.data is frame
    assert original == 7


def test_generated_import_preserves_existing_notebook_names(tmp_path):
    path = tmp_path / "helpers.ipynb"
    sources = [
        "import pylocuszoom as pl\nEqtlInput = 7\n_pylz_EqtlInput = 8",
        "options = pl.PanelInputs(eqtl_df=frame)",
        "total = EqtlInput + _pylz_EqtlInput",
    ]
    nbformat.write(
        nbformat.v4.new_notebook(cells=[nbformat.v4.new_code_cell(s) for s in sources]),
        path,
    )
    rewrite_notebook(path)
    namespace = {"frame": pd.DataFrame({"pos": [10]})}
    for cell in nbformat.read(path, as_version=4).cells:
        exec(compile(cell.source, str(path), "exec"), namespace)
    assert namespace["options"].eqtl.data is namespace["frame"]
    assert namespace["total"] == 15


def test_late_notebook_conflict_has_cell_location_and_preserves_bytes(tmp_path):
    path = tmp_path / "notebook.ipynb"
    cells = [
        "import pylocuszoom as pl",
        "pl.PanelInputs(eqtl_df=f)",
        "pl.PanelInputs(eqtl=old, eqtl_df=f)",
    ]
    nbformat.write(
        nbformat.v4.new_notebook(cells=[nbformat.v4.new_code_cell(s) for s in cells]),
        path,
    )
    original = path.read_bytes()
    with pytest.raises(ValueError, match=r"notebook.ipynb.*cell 3.*eqtl"):
        rewrite_notebook(path)
    assert path.read_bytes() == original


@pytest.mark.parametrize(
    ("before_use", "after_use"),
    [
        ([], []),
        ([], ["from pylocuszoom import EqtlInput"]),
        (["from pylocuszoom import EqtlInput as Aliased"], []),
        (["%matplotlib inline\n# from pylocuszoom import EqtlInput"], []),
    ],
    ids=["module_alias", "late_import", "aliased_model", "notebook_magic"],
)
def test_migrated_notebook_runs_in_cell_order(tmp_path, before_use, after_use):
    path = tmp_path / "analysis.ipynb"
    sources = [
        "import pylocuszoom as pl",
        *before_use,
        "options = pl.PanelInputs(eqtl_df=frame, finemapping_df=frame)",
        *after_use,
    ]
    notebook = nbformat.v4.new_notebook(
        cells=[nbformat.v4.new_code_cell(source) for source in sources]
    )
    nbformat.write(notebook, path)

    rewrite_notebook(path)

    rewritten = nbformat.read(path, as_version=4)
    frame = pd.DataFrame({"pos": [100]})
    namespace = {"frame": frame}
    for cell in rewritten.cells:
        if cell.source.startswith("%"):
            assert cell.source in before_use
        else:
            exec(compile(cell.source, str(path), "exec"), namespace)
    assert namespace["options"].eqtl.data is frame
    assert namespace["options"].finemapping.data is frame

    migrated = path.read_bytes()
    rewrite_notebook(path)
    assert path.read_bytes() == migrated


@pytest.mark.parametrize("docstring_separator", ["\n", "; "])
def test_migration_keeps_future_import_first_on_a_mixed_statement_line(
    tmp_path, docstring_separator
):
    path = tmp_path / "analysis.py"
    path.write_text(
        f'"Original docstring"{docstring_separator}'
        "from __future__ import annotations; import pylocuszoom as pl; "
        "options = pl.PanelInputs(eqtl_df=frame)\n"
    )
    frame = pd.DataFrame({"pos": [100]})
    namespace = {"frame": frame}

    rewrite_py(path)

    exec(compile(path.read_text(), str(path), "exec"), namespace)
    assert namespace["__doc__"] == "Original docstring"
    assert namespace["options"].eqtl.data is frame
