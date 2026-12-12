"""Migrate configuration calls in notebooks without leaving unresolved names."""

import nbformat
import pandas as pd
import pytest

from scripts.migrate_to_config_models import rewrite_notebook, rewrite_py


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
