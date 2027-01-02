"""Guard the documentation facts that drifted from the code.

Each check exists because prose cannot be trusted to track a value that lives
somewhere else. The first pins every pytest command line in the docs to what
``addopts`` already supplies. The second pins the public-surface table in
CODEMAP.md to ``pylocuszoom.__all__``. The third pins the USER_GUIDE API
Stability tables to the core and toolbox tiers of ``__all__``. The fourth
resolves the links to this repository's own files, which the link checker
skips. The fifth pins the version in CITATION.cff and the bio.tools entry to
the package's. The sixth looks up each name that the design docs quote in the
source. The seventh keeps the version of a hook in the hook config alone.
"""

import json
import re
from pathlib import Path

import pytest

import pylocuszoom

REPO_ROOT = Path(__file__).resolve().parents[1]

DOCUMENTED_COMMAND_FILES = [
    "CONTRIBUTING.md",
    "README.md",
    "docs/TESTING.md",
    "docs/DEVELOPMENT.md",
    ".pre-commit-config.yaml",
    ".github/workflows/ci.yml",
]

INVOCATION = re.compile(r"(?:uv run|run:|entry:)[^|]*pytest")

REDUNDANT_FLAGS = [
    re.compile(r"-n\s+\d"),
    re.compile(r"--timeout[=\s]"),
    re.compile(r"--cov(?![a-z-])"),
    re.compile(r"--cov-report"),
    re.compile(r"(?<![\w-])-v(?![\w-])"),
    re.compile(r'-m\s+["\']?not\s+integration'),
]


def test_addopts_still_supplies_every_flag_this_guard_strips(pytestconfig):
    """The flags this test bans are exactly the ones addopts sets."""
    addopts = " ".join(pytestconfig.getini("addopts"))

    for flag in (
        "-n 3",
        "--timeout=",
        "--cov=",
        "--cov-report=",
        "-v",
        "not integration",
    ):
        assert flag in addopts


def test_no_doc_repeats_a_flag_addopts_already_supplies():
    """A pytest command in the docs carries no flag addopts already sets."""
    offenders = []

    for relative in DOCUMENTED_COMMAND_FILES:
        path = REPO_ROOT / relative
        for number, line in enumerate(path.read_text().splitlines(), start=1):
            if not INVOCATION.search(line) or "--no-cov" in line:
                continue
            for pattern in REDUNDANT_FLAGS:
                if pattern.search(line):
                    offenders.append(f"{relative}:{number}: {line.strip()}")
                    break

    assert not offenders, (
        "These command lines repeat a flag that addopts already supplies:\n"
        + "\n".join(offenders)
    )


def test_codemap_lists_every_public_name():
    """Every name in __all__ appears in the CODEMAP public-surface table."""
    codemap = (REPO_ROOT / "docs" / "CODEMAP.md").read_text()
    missing = [name for name in pylocuszoom.__all__ if f"`{name}`" not in codemap]

    assert not missing, (
        "Add these to the Public API Surface table in docs/CODEMAP.md: "
        + ", ".join(sorted(missing))
    )


def _all_tiers() -> tuple[set[str], set[str]]:
    """Split ``__all__`` in ``__init__.py`` at its ``# Toolbox`` comment."""
    source = (REPO_ROOT / "src" / "pylocuszoom" / "__init__.py").read_text()
    block = source[source.index("__all__ = [") :]
    block = block[: block.index("\n]")]
    core, toolbox = block.split("# Toolbox", 1)
    return set(re.findall(r'"(\w+)"', core)), set(re.findall(r'"(\w+)"', toolbox))


def _guide_tiers() -> tuple[set[str], set[str]]:
    """Read the names in the USER_GUIDE API Stability Core and Toolbox tables."""
    guide = (REPO_ROOT / "docs" / "USER_GUIDE.md").read_text()
    section = guide[guide.index("## API Stability") :]
    section = section[: section.index("\n---")]
    core, toolbox = section.split("### Toolbox", 1)

    def table_names(text: str) -> set[str]:
        rows = (line for line in text.splitlines() if line.startswith("|"))
        return {name for row in rows for name in re.findall(r"`(\w+)`", row)}

    return table_names(core), table_names(toolbox)


def test_all_tiers_partition_the_exported_names():
    """The two commented blocks of __all__ hold every export exactly once."""
    core, toolbox = _all_tiers()

    assert not core & toolbox
    assert core | toolbox == set(pylocuszoom.__all__)


def test_user_guide_api_stability_tables_match_all_tiers():
    """The USER_GUIDE Core and Toolbox tables list exactly the two __all__ tiers."""
    core, toolbox = _all_tiers()
    guide_core, guide_toolbox = _guide_tiers()

    assert guide_core == core, (
        f"Core tier missing from USER_GUIDE: {sorted(core - guide_core)}; "
        f"listed but not core: {sorted(guide_core - core)}"
    )
    assert guide_toolbox == toolbox, (
        f"Toolbox tier missing from USER_GUIDE: {sorted(toolbox - guide_toolbox)}; "
        f"listed but not toolbox: {sorted(guide_toolbox - toolbox)}"
    )


OWN_BLOB_LINK = re.compile(
    r"https://github\.com/michael-denyer/pyLocusZoom/blob/main/([^\s)#]+)(?:#([^\s)]+))?"
)


def _heading_anchors(markdown: str) -> set[str]:
    """Return the anchors GitHub gives the headings of a markdown file."""
    prose = re.sub(r"^```.*?^```", "", markdown, flags=re.M | re.S)
    headings = re.findall(r"^#+\s+(.+?)\s*$", prose, flags=re.M)
    return {
        re.sub(r"[^\w\- ]", "", heading.lower()).replace(" ", "-")
        for heading in headings
    }


def test_links_to_this_repository_name_files_and_headings_that_exist():
    """An absolute link to a file on main resolves in this checkout.

    lychee.toml excludes these links from the network check, because
    github.com answers 503 for them when several CI runs are queued, so this
    is the only check they get.
    """
    broken = []
    links = 0

    for path in sorted(REPO_ROOT.glob("*.md")) + sorted(REPO_ROOT.glob("docs/**/*.md")):
        for target, anchor in OWN_BLOB_LINK.findall(path.read_text()):
            links += 1
            file = REPO_ROOT / target
            if not file.is_file():
                broken.append(f"{path.name}: {target} does not exist")
            elif anchor and anchor not in _heading_anchors(file.read_text()):
                broken.append(f"{path.name}: {target} has no heading #{anchor}")

    assert links, "no link to this repository found; has the URL form changed?"
    assert not broken, "\n".join(broken)


def test_citation_and_registry_entry_carry_the_package_version():
    """CITATION.cff and the bio.tools entry name the version in pyproject.toml.

    Nothing regenerates either file on a version bump, and the bio.tools
    entry is published from docs/biotools.json on release.
    """
    pyproject = (REPO_ROOT / "pyproject.toml").read_text()
    version = re.search(r'^version = "(.+)"$', pyproject, flags=re.M).group(1)
    citation = (REPO_ROOT / "CITATION.cff").read_text()
    entry = json.loads((REPO_ROOT / "docs" / "biotools.json").read_text())

    assert re.search(r"^version: (.+)$", citation, flags=re.M).group(1) == version
    assert entry["version"] == [version]


def _missing_names(doc: str) -> list[str]:
    """Return the code spans of a doc that name something the source lacks."""
    files = [
        REPO_ROOT / "pyproject.toml",
        *(REPO_ROOT / "src" / "pylocuszoom").rglob("*.py"),
    ]
    paths = [
        "/" + path.relative_to(REPO_ROOT).as_posix()
        for path in [*files, *(REPO_ROOT / "tests").rglob("*.py")]
    ]
    words = set(re.findall(r"\w+", " ".join(paths)))
    for path in files:
        words.update(re.findall(r"\w+", path.read_text()))

    def exists(name: str) -> bool:
        if re.fullmatch(r"[\w/]+\.py", name):
            return any(path.endswith("/" + name) for path in paths)
        without_globs = re.sub(r"\w+_\*", "", name)
        return set(re.findall(r"[A-Za-z_]\w{2,}", without_globs)) <= words

    quoted = re.findall(r"`([^`\n]+)`", (REPO_ROOT / doc).read_text())
    assert quoted, f"{doc} quotes no names; has its format changed?"
    return sorted({name for name in quoted if not exists(name)})


@pytest.mark.parametrize(
    "doc", ["CONTEXT.md", "docs/ARCHITECTURE.md", "docs/CODEMAP.md"]
)
def test_design_docs_quote_only_names_that_exist_in_the_source(doc):
    """A renamed class or module leaves its old name behind in the docs."""
    missing = _missing_names(doc)

    assert not missing, (
        f"{doc} quotes names that src/pylocuszoom does not have: {missing}. "
        "Use the current name, or delete the sentence if it describes removed code."
    )


def test_no_doc_repeats_a_version_the_hook_config_pins():
    """A doc that copies a hook's version is wrong after the next bump."""
    config = (REPO_ROOT / ".pre-commit-config.yaml").read_text()
    versions = set(re.findall(r"(?:# \S*?v|==|@)(\d+\.\d+\.\d+)\b", config))
    assert versions, "no pinned version found; has the config format changed?"
    copied = re.compile(
        r"(?<!>=)(?<![\d.])(?:" + "|".join(map(re.escape, versions)) + r")(?![\d.]*\d)"
    )

    offenders = [
        f"{path.relative_to(REPO_ROOT)}:{number}: {line.strip()}"
        for path in sorted([*REPO_ROOT.glob("*.md"), *REPO_ROOT.glob("docs/*.md")])
        if path.name != "CHANGELOG.md"
        for number, line in enumerate(path.read_text().splitlines(), start=1)
        if copied.search(line)
    ]

    assert not offenders, (
        "Delete the version and link to .pre-commit-config.yaml instead, or give "
        "the `prek run <hook>` command:\n" + "\n".join(offenders)
    )
