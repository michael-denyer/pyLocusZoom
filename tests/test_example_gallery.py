"""The README gallery can be imported and individual plots generated offline."""

import runpy
import warnings
from pathlib import Path

import numpy as np
import pytest

from tests.conftest import write_canine_map_set

EXAMPLES = Path(__file__).resolve().parents[1] / "examples"


def test_import_does_not_build_the_gallery(tmp_path, monkeypatch, cache_home):
    monkeypatch.chdir(tmp_path)
    state = np.random.get_state()
    with warnings.catch_warnings():
        filters = warnings.filters.copy()
        runpy.run_path(str(EXAMPLES / "generate_example_plots.py"))
        runpy.run_path(str(EXAMPLES / "gallery/fixtures.py"))
        assert warnings.filters == filters
    np.testing.assert_equal(np.random.get_state(), state)
    assert not list(tmp_path.iterdir())


def test_miami_runs_alone_without_recombination_maps(tmp_path, monkeypatch, cache_home):
    from examples.generate_example_plots import main

    monkeypatch.chdir(tmp_path)
    main(["miami"])

    files = {
        path.relative_to(tmp_path).as_posix(): path
        for path in tmp_path.rglob("*")
        if path.is_file()
    }
    assert set(files) == {
        "examples/matplotlib/miami_plot.png",
        "examples/plotly/miami_plotly.html",
        "examples/bokeh/miami_bokeh.html",
    }
    for path in files.values():
        if path.suffix == ".png":
            assert path.read_bytes().startswith(b"\x89PNG\r\n\x1a\n")
        else:
            assert "Discovery vs Replication GWAS" in path.read_text(encoding="utf-8")


def test_heatmap_and_regional_data_share_the_original_random_stream():
    from examples.gallery import fixtures

    state = np.random.get_state()
    matrix, gwas = fixtures.ld_heatmap()

    assert matrix.columns.tolist() == matrix.index.tolist() == gwas["rs"].tolist()
    assert matrix.loc["rs5", "rs8"] == pytest.approx(0.35860299132534074)
    lead = gwas.loc[gwas["p_value"].idxmin()]
    assert (lead["rs"], lead["pos"]) == ("rs5", 1_365_871)
    np.testing.assert_equal(np.random.get_state(), state)


def test_skipped_overlay_aborts_export_and_restores_warnings(
    tmp_path, monkeypatch, cache_home
):
    from examples.generate_example_plots import main

    monkeypatch.chdir(tmp_path)
    write_canine_map_set(cache_home / "recombination_maps", "pos\n13000000\n")
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always", UserWarning)
        with pytest.raises(UserWarning, match="Recombination overlay skipped"):
            main(["regional_recomb"])
        warnings.warn("after rendering", UserWarning)
        assert str(caught[-1].message) == "after rendering"
    assert not any(path.is_file() for path in Path("examples").rglob("*"))
