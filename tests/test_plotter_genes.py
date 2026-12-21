"""Supplied and automatically fetched annotations on the regional gene track."""

from unittest.mock import Mock, patch

import pandas as pd
import pytest

from pylocuszoom import DisplayConfig, PanelInputs, ValidationError
from pylocuszoom._gene_source import GeneAnnotations
from pylocuszoom.backends import BUILTIN_BACKENDS
from pylocuszoom.plotter import LocusZoomPlotter
from tests.figure_probes import PROBES
from tests.reference_mocks import (
    gene_transcript_exon_payload,
    ok_response,
    refseq_payload,
)


class TestSuppliedExons:
    @pytest.fixture
    def genes(self):
        return pd.DataFrame(
            {
                "chr": ["chr1", "1", "2"],
                "gene_name": ["same"] * 3,
                "gene_id": ["g1", "g2", "g3"],
                "start": [30, 140, 30],
                "end": [155, 360, 360],
                "strand": ["+", "-", "+"],
            },
            index=[3, 3, 3],
        )

    def _bands(self, backend, genes, exons, *, end=290):
        gwas = pd.DataFrame({"chr": [1, 1], "pos": [100, 200], "p_value": [0.1, 0.01]})
        fig = LocusZoomPlotter(species=None, backend=backend).plot(
            gwas,
            chrom=1,
            start=40,
            end=end,
            display=DisplayConfig(show_recombination=False, snp_labels=False),
            panels=PanelInputs(genes_df=genes, exons_df=exons),
        )
        return sorted(
            (box.x0, box.x1, round(box.y0, 3))
            for box in PROBES[backend].boxes(fig, panel=1)
            if box.y1 - box.y0 == pytest.approx(0.2)
        )

    @pytest.mark.parametrize("backend", BUILTIN_BACKENDS)
    def test_shared_name_uses_one_containing_gene_before_region_clipping(
        self, backend, genes
    ):
        exons = genes[["chr", "gene_name"]].assign(
            start=[50, 270, 70], end=[80, 300, 75]
        )
        assert self._bands(backend, genes.iloc[::-1], exons) == [
            (50, 80, -0.05),
            (270, 290, 0.30),
        ]

    @pytest.mark.parametrize("backend", BUILTIN_BACKENDS)
    def test_parent_id_resolves_overlapping_genes(self, backend, genes):
        exons = genes.iloc[:2][["chr", "gene_name", "gene_id"]].assign(
            start=[148, 141], end=[150, 145]
        )
        assert self._bands(backend, genes, exons) == [
            (141, 145, 0.30),
            (148, 150, -0.05),
        ]

    @pytest.mark.parametrize("backend", BUILTIN_BACKENDS)
    def test_zooming_does_not_change_an_explicit_parent_to_a_namesake(
        self, backend, genes
    ):
        genes = genes.iloc[:2].assign(gene_id=[None, "g2"])
        exons = genes.iloc[:1].assign(gene_id="g2", start=90, end=95)
        for end in (290, 125):
            with pytest.warns(UserWarning, match="90-95 for 'g2'"):
                bands = self._bands(backend, genes, exons, end=end)
            assert (90, 95) not in [(start, stop) for start, stop, _ in bands]

    def test_ambiguous_exon_needs_parent_id(self, genes):
        exons = pd.DataFrame(
            {"chr": [1], "gene_name": ["same"], "start": [141], "end": [145]}
        )
        with pytest.raises(ValidationError, match="same.*gene_id"):
            self._bands("matplotlib", genes, exons)

    def test_duplicate_parent_columns_are_ambiguous(self, genes):
        exons = genes.iloc[:1].assign(start=50, end=80)
        exons = pd.concat([exons, exons[["gene_id"]].assign(gene_id="g2")], axis=1)
        with pytest.raises(ValidationError, match="gene_id"):
            self._bands("matplotlib", genes, exons)

    def test_parent_ids_must_be_scalar(self, genes):
        exons = genes.iloc[:1].assign(start=50, end=80, gene_id=[["g1", "g2"]])
        with pytest.raises(ValidationError, match="gene_id"):
            self._bands("matplotlib", genes, exons)

    @pytest.mark.parametrize("backend", BUILTIN_BACKENDS)
    def test_missing_id_uses_strand_and_unknown_id_never_falls_back(
        self, backend, genes
    ):
        exons = genes.iloc[:2].assign(
            gene_id=[pd.NA, "other"], start=[141, 270], end=[145, 280]
        )
        with pytest.warns(UserWarning, match="matches 1 exon.*270-280 for 'other'"):
            bands = self._bands(backend, genes, exons)
        assert bands == [
            (140, 290, 0.3),
            (141, 145, -0.05),
        ]

    def test_exons_without_a_compatible_gene_warn_once(self, genes):
        exons = pd.DataFrame(
            {
                "chr": ["1"] * 3,
                "gene_name": ["same"] * 3,
                "gene_id": ["g1", "other", "g2"],
                "start": [50, 270, 100],
                "end": [80, 280, 120],
            }
        )
        with pytest.warns(UserWarning, match="exons_df") as caught:
            bands = self._bands("matplotlib", genes, exons)

        assert [str(w.message) for w in caught if "exons_df" in str(w.message)] == [
            "exons_df: no gene in genes_df matches 2 exon(s), including 270-280 "
            "for 'other', so they are not drawn. Match gene_id, or gene_name with "
            "a containing span and the same strand."
        ]
        assert bands == [(50, 80, -0.05), (140, 290, 0.3)]

    @pytest.mark.parametrize(
        "start,end,shown", [(270.0, 280.0, "270-280"), (270.5, 280.0, "270.5-280")]
    )
    def test_unmatched_exon_coordinates_print_as_supplied(
        self, genes, start, end, shown
    ):
        exons = pd.DataFrame(
            {
                "chr": ["1"],
                "gene_name": ["same"],
                "gene_id": ["other"],
                "start": [start],
                "end": [end],
            }
        )
        with pytest.warns(UserWarning, match="exons_df") as caught:
            self._bands("matplotlib", genes, exons)

        assert any(f"including {shown} for" in str(w.message) for w in caught)

    def test_malformed_exons_raise_naming_the_frame(
        self, small_regional_gwas_df, sample_genes_df
    ):
        """An exon frame with 'chrom' for 'chr' used to raise a bare KeyError."""
        exons = pd.DataFrame(
            {
                "chrom": [1],
                "start": [1110000],
                "end": [1120000],
                "gene_name": ["GENE_A"],
            }
        )

        with pytest.raises(ValidationError, match="(?s)exons_df.*'chr'"):
            LocusZoomPlotter(species=None).plot(
                small_regional_gwas_df,
                chrom=1,
                start=1000000,
                end=2000000,
                display=DisplayConfig(show_recombination=False),
                panels=PanelInputs(genes_df=sample_genes_df, exons_df=exons),
            )


class TestAutoGenes:
    """Tests for automatic gene fetching from Ensembl."""

    def test_automatic_genes_requires_a_source(self, small_regional_gwas_df):
        plotter = LocusZoomPlotter(species=None)
        with (
            patch("pylocuszoom.plotter.get_genes_for_build") as fetch,
            pytest.raises(ValidationError, match="species.*genes"),
        ):
            plotter.plot(
                small_regional_gwas_df,
                chrom=1,
                start=1_000_000,
                end=2_000_000,
                display=DisplayConfig(auto_genes=True, show_recombination=False),
            )
        fetch.assert_not_called()

    @pytest.fixture
    def two_gene_track_df(self):
        """Sample gene DataFrame for testing."""
        return pd.DataFrame(
            {
                "chr": ["1", "1"],
                "start": [1100000, 1300000],
                "end": [1200000, 1400000],
                "gene_name": ["GENE1", "GENE2"],
                "strand": ["+", "-"],
            }
        )

    def test_plot_with_auto_genes_enabled(self, small_regional_gwas_df):
        """Label the gene track with the genes the reference source returned."""
        mock_genes = pd.DataFrame(
            {
                "chr": ["1", "1"],
                "start": [1000000, 1500000],
                "end": [1200000, 1700000],
                "gene_name": ["GENE1", "GENE2"],
                "strand": ["+", "-"],
            }
        )

        plotter = LocusZoomPlotter(species="human", auto_genes=True)

        with patch(
            "pylocuszoom.plotter.get_genes_for_build",
            return_value=GeneAnnotations(mock_genes, pd.DataFrame()),
        ):
            fig = plotter.plot(
                small_regional_gwas_df,
                chrom=1,
                start=1000000,
                end=2000000,
            )

        gene_track_ax = fig.get_axes()[1]
        assert [text.get_text() for text in gene_track_ax.texts] == ["GENE1", "GENE2"]

    @pytest.mark.parametrize(
        "species,payload",
        [
            ("human", gene_transcript_exon_payload()),
            ("canine", refseq_payload()),
        ],
    )
    def test_auto_genes_draws_exons(
        self, small_regional_gwas_df, tmp_path, species, payload, recwarn
    ):
        """auto_genes draws exon structure, whichever source served the genes."""
        from matplotlib.patches import Rectangle

        from pylocuszoom.gene_track import INTRON_HEIGHT

        plotter = LocusZoomPlotter(species=species, auto_genes=True)

        with (
            patch("pylocuszoom.reference_genes.cache_root", return_value=tmp_path),
            patch("pylocuszoom._http.requests.get", return_value=ok_response(payload)),
        ):
            fig = plotter.plot(
                small_regional_gwas_df,
                chrom=1,
                start=1_000_000,
                end=2_000_000,
                display=DisplayConfig(show_recombination=False),
            )

        introns = [
            rect
            for ax in fig.get_axes()
            for rect in ax.patches
            if isinstance(rect, Rectangle)
            and abs(rect.get_height() - INTRON_HEIGHT) < 1e-9
        ]
        assert introns, "no intron line drawn, so the gene track has no exons"
        assert not [w for w in recwarn if "exons_df" in str(w.message)]

    def test_plot_auto_genes_warns_when_source_fails(
        self, small_regional_gwas_df, tmp_path
    ):
        """A gene-source outage warns instead of passing as an empty region."""
        plotter = LocusZoomPlotter(species="canine", auto_genes=True)
        unavailable = Mock(ok=False, status_code=503, text="Service Unavailable")

        with (
            patch("pylocuszoom.reference_genes.cache_root", return_value=tmp_path),
            patch("pylocuszoom._http.time.sleep"),
            patch("pylocuszoom._http.requests.get", return_value=unavailable),
            pytest.warns(
                UserWarning, match=r"chr1:1000000-2000000.*UCSC.*503"
            ) as caught,
        ):
            fig = plotter.plot(
                small_regional_gwas_df,
                chrom=1,
                start=1000000,
                end=2000000,
                display=DisplayConfig(show_recombination=False),
            )

        assert [w.filename for w in caught] == [__file__]
        assert fig is not None

    def test_assembly_mismatch_warning_points_at_the_plot_call(
        self, small_regional_gwas_df, tmp_path
    ):
        """The warning names the caller's line on a fetch and on a cache hit."""
        plotter = LocusZoomPlotter(
            species="human", genome_build="GRCh37", auto_genes=True
        )

        with (
            patch("pylocuszoom.reference_genes.cache_root", return_value=tmp_path),
            patch(
                "pylocuszoom._http.requests.get",
                return_value=ok_response(gene_transcript_exon_payload()),
            ) as mock_get,
        ):
            for _source in ("fetch", "cache"):
                with pytest.warns(UserWarning, match="assembly 'GRCh38'") as caught:
                    plotter.plot(
                        small_regional_gwas_df,
                        chrom=1,
                        start=1_000_000,
                        end=2_000_000,
                        display=DisplayConfig(show_recombination=False),
                    )
                assert [w.filename for w in caught] == [__file__]

        assert mock_get.call_count == 1

    def test_plot_stacked_auto_genes_overrides_constructor(
        self, small_regional_gwas_df
    ):
        """plot_stacked(auto_genes=True) fetches genes on a plotter built without it."""
        mock_genes = pd.DataFrame(
            {
                "chr": ["1"],
                "start": [1200000],
                "end": [1400000],
                "gene_name": ["GENE1"],
                "strand": ["+"],
            }
        )
        plotter = LocusZoomPlotter(species="human")

        with patch(
            "pylocuszoom.plotter.get_genes_for_build",
            return_value=GeneAnnotations(mock_genes, pd.DataFrame()),
        ) as mock_fetch:
            fig = plotter.plot_stacked(
                [small_regional_gwas_df],
                chrom=1,
                start=1000000,
                end=2000000,
                display=DisplayConfig(show_recombination=False, auto_genes=True),
            )

        mock_fetch.assert_called_once()
        assert len(fig.get_axes()) == 2

    def test_plot_auto_genes_disabled_by_default(self, small_regional_gwas_df):
        """Without auto_genes a plot reaches no reference source."""
        plotter = LocusZoomPlotter(species="canine")

        with patch("pylocuszoom.plotter.get_genes_for_build") as mock_fetch:
            plotter.plot(
                small_regional_gwas_df,
                chrom=1,
                start=1000000,
                end=2000000,
                display=DisplayConfig(show_recombination=False),
            )

        assert not mock_fetch.called, "auto_genes is off, so no gene fetch is allowed"

    def test_plot_auto_genes_respects_explicit_genes_df(
        self, small_regional_gwas_df, two_gene_track_df
    ):
        """Draw the caller's own genes, and fetch nothing, when genes_df is given."""
        plotter = LocusZoomPlotter(species="human", auto_genes=True)

        with patch("pylocuszoom.plotter.get_genes_for_build") as mock_fetch:
            fig = plotter.plot(
                small_regional_gwas_df,
                chrom=1,
                start=1000000,
                end=2000000,
                panels=PanelInputs(genes_df=two_gene_track_df),
            )

            mock_fetch.assert_not_called()

        gene_track_ax = fig.get_axes()[1]
        assert [
            (text.get_text(), text.get_position()[0]) for text in gene_track_ax.texts
        ] == [("GENE1", 1150000.0), ("GENE2", 1350000.0)]
