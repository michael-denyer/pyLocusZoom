# tests/test_ucsc.py
"""Tests for the UCSC gene source and the build-to-source router.

Ensembl retired CanFam3.1, CanFam4 and FelCat9 and its archive REST hosts
redirect to a help page, so these builds have no Ensembl source at any URL.
UCSC hosts all three, which is the only reason this client exists.
"""

from unittest.mock import patch

import pandas as pd
import pytest

from tests.reference_mocks import ok_response, refseq_payload, ros_cfam_gene_payload


class TestUCSCGeneFetch:
    @pytest.mark.parametrize("start", [1, 100])
    def test_first_requested_base_is_included(self, start):
        from pylocuszoom.ucsc import fetch_track_frames

        transcript = {
            "name": "NM_1",
            "name2": "BOUNDARY",
            "txStart": start - 1,
            "txEnd": start,
            "exonStarts": str(start - 1),
            "exonEnds": str(start),
        }

        def response_for_window(url, *, params, **kwargs):
            assert params["end"] == 200
            rows = [transcript] if params["start"] == start - 1 else []
            return ok_response({"ncbiRefSeq": rows})

        with patch("pylocuszoom._http.requests.get", side_effect=response_for_window):
            genes, exons = fetch_track_frames("canFam3", "1", start, 200)

        assert genes[["gene_name", "start", "end"]].values.tolist() == [
            ["BOUNDARY", start, start]
        ]
        assert exons[["start", "end"]].values.tolist() == [[start, start]]

    def test_transcripts_collapse_to_one_gene(self):
        """Two transcripts of one symbol become one row spanning both."""
        from pylocuszoom.ucsc import fetch_track_frames

        with patch(
            "pylocuszoom._http.requests.get",
            return_value=ok_response(refseq_payload()),
        ):
            genes, _ = fetch_track_frames("canFam3", "1", 1_000_000, 1_200_000)

        assert genes["gene_name"].tolist() == ["NFATC1"]
        row = genes.iloc[0]
        assert row["start"] == 1027021, "UCSC txStart is 0-based, output is 1-based"
        assert row["end"] == 1121362, "widest transcript end wins"
        assert row["strand"] == "-"

    def test_biotype_filter_drops_non_coding(self):
        """The default protein_coding filter drops XR_/NR_ only genes."""
        from pylocuszoom.ucsc import fetch_track_frames

        with patch(
            "pylocuszoom._http.requests.get",
            return_value=ok_response(refseq_payload()),
        ):
            all_genes, _ = fetch_track_frames(
                "canFam3", "1", 1_000_000, 1_200_000, biotype=""
            )

        assert set(all_genes["gene_name"]) == {"NFATC1", "LOC111090558"}
        non_coding = all_genes[all_genes.gene_name == "LOC111090558"]
        assert non_coding["biotype"].iloc[0] == "non_coding"

    def test_biotype_filter_drops_the_exons_of_filtered_loci(self):
        from pylocuszoom.ucsc import fetch_track_frames

        with patch(
            "pylocuszoom._http.requests.get",
            return_value=ok_response(refseq_payload()),
        ):
            genes, exons = fetch_track_frames("canFam3", "1", 1_000_000, 1_200_000)

        assert set(genes["gene_name"]) == {"NFATC1"}
        assert set(exons["gene_name"]) == {"NFATC1"}

    def test_biotype_filter_keeps_exons_by_locus_not_symbol(self):
        from pylocuszoom.ucsc import fetch_track_frames

        payload = refseq_payload()
        payload["ncbiRefSeq"].append(
            {
                "name": "XR_000001.1",
                "name2": "NFATC1",
                "chrom": "chr1",
                "strand": "-",
                "txStart": 1150000,
                "txEnd": 1151000,
                "exonStarts": "1150000,",
                "exonEnds": "1151000,",
            }
        )
        with patch("pylocuszoom._http.requests.get", return_value=ok_response(payload)):
            genes, exons = fetch_track_frames("canFam3", "1", 1_000_000, 1_200_000)

        assert genes[["gene_name", "end"]].values.tolist() == [["NFATC1", 1121362]]
        assert not exons.empty
        assert exons["end"].max() <= 1121362

    def test_rows_record_the_assembly(self):
        """Every row names the assembly, matching the Ensembl frame's shape."""
        from pylocuszoom.ucsc import fetch_track_frames

        with patch(
            "pylocuszoom._http.requests.get",
            return_value=ok_response(refseq_payload()),
        ):
            genes, _ = fetch_track_frames("canFam3", "1", 1_000_000, 1_200_000)

        assert genes["assembly"].tolist() == ["CanFam3.1"]

    def test_exons_carry_their_gene_name(self):
        """Exons name their gene, so the gene track can match them to a row."""
        from pylocuszoom.ucsc import fetch_track_frames

        with patch(
            "pylocuszoom._http.requests.get",
            return_value=ok_response(refseq_payload()),
        ):
            _, exons = fetch_track_frames(
                "canFam3", "1", 1_000_000, 1_200_000, biotype=""
            )

        assert set(exons["gene_name"]) == {"NFATC1", "LOC111090558"}
        assert exons["start"].min() == 1003648, "exonStarts are 0-based too"
        assert exons["assembly"].unique().tolist() == ["CanFam3.1"]

    def test_empty_region_keeps_the_columns(self):
        """A gene-free region yields frames that still round-trip through CSV."""
        from pylocuszoom.ucsc import fetch_track_frames

        with patch(
            "pylocuszoom._http.requests.get",
            return_value=ok_response({"ncbiRefSeq": []}),
        ):
            genes, exons = fetch_track_frames("canFam3", "1", 1_000_000, 1_200_000)

        assert genes.empty and exons.empty
        assert "gene_name" in genes.columns
        assert "assembly" in genes.columns
        assert "exon_id" in exons.columns

    def test_missing_symbol_uses_same_transcript_for_gene_and_exons(self):
        from pylocuszoom.ucsc import fetch_track_frames

        transcript = refseq_payload()["ncbiRefSeq"][0]
        del transcript["name2"]
        with patch(
            "pylocuszoom._http.requests.get",
            return_value=ok_response({"ncbiRefSeq": [transcript]}),
        ):
            genes, exons = fetch_track_frames("canFam3", "1", 1_000_000, 1_200_000)
        assert genes["gene_name"].tolist() == [transcript["name"]]
        assert exons["gene_name"].tolist() == [transcript["name"]] * 2
        assert exons["gene_id"].tolist() == [genes.iloc[0]["gene_id"]] * 2

    @pytest.mark.parametrize("reverse", [False, True])
    def test_same_symbol_keeps_distinct_loci_and_opposite_strands(self, reverse):
        from pylocuszoom.ucsc import fetch_track_frames

        rows = [
            {
                "name": f"NM_{i}",
                "name2": "shared",
                "strand": strand,
                "txStart": start,
                "txEnd": end,
                "exonStarts": f"{exon},",
                "exonEnds": f"{exon + 10},",
            }
            for i, (start, end, strand, exon) in enumerate(
                [(10, 100, "+", 30), (20, 95, "-", 40), (200, 300, "+", 210)]
            )
        ]
        if reverse:
            rows.reverse()
        with patch(
            "pylocuszoom._http.requests.get",
            return_value=ok_response({"ncbiRefSeq": rows}),
        ):
            genes, exons = fetch_track_frames("canFam3", "1", 1, 400)
        assert genes[["start", "end", "strand"]].values.tolist() == [
            [11, 100, "+"],
            [21, 95, "-"],
            [201, 300, "+"],
        ]
        assert exons[["start", "end", "strand"]].values.tolist() == [
            [31, 40, "+"],
            [41, 50, "-"],
            [211, 220, "+"],
        ]

    def test_api_error_raises(self):
        """A service failure stays distinct from an empty region."""
        import requests

        from pylocuszoom.exceptions import UCSCAPIError
        from pylocuszoom.ucsc import fetch_track_frames

        with (
            patch("pylocuszoom._http.time.sleep"),
            patch(
                "pylocuszoom._http.requests.get",
                side_effect=requests.exceptions.ConnectionError("network down"),
            ),
            pytest.raises(UCSCAPIError),
        ):
            fetch_track_frames("canFam3", "1", 1_000_000, 1_200_000)

    def test_a_build_ucsc_serves_no_genes_for_is_rejected(self):
        from pylocuszoom.exceptions import ValidationError
        from pylocuszoom.ucsc import ucsc_source

        with pytest.raises(ValidationError, match="GRCh38"):
            ucsc_source("GRCh38")


class TestUCSCCaching:
    def test_old_window_cache_is_refetched(self, tmp_path):
        from pylocuszoom._gene_cache import save_annotations
        from pylocuszoom._gene_source import empty_annotations
        from pylocuszoom.reference_genes import get_genes_for_build
        from pylocuszoom.ucsc import ucsc_source

        start, end = 1_000_000, 1_200_000
        save_annotations(empty_annotations(), tmp_path, "canFam3", "1", start, end)

        with patch(
            "pylocuszoom._http.requests.get",
            return_value=ok_response(refseq_payload()),
        ):
            annotations = get_genes_for_build(
                ucsc_source("canFam3"), 1, start, end, cache_dir=tmp_path
            )

        assert annotations.genes["gene_name"].tolist() == ["NFATC1"]

    def test_second_call_is_served_from_cache(self, tmp_path):
        from pylocuszoom.reference_genes import get_genes_for_build
        from pylocuszoom.ucsc import ucsc_source

        with patch(
            "pylocuszoom._http.requests.get",
            return_value=ok_response(refseq_payload()),
        ) as mock_get:
            first = get_genes_for_build(
                ucsc_source("canFam3"), "1", 1_000_000, 1_200_000, cache_dir=tmp_path
            )
            second = get_genes_for_build(
                ucsc_source("canFam3"), "1", 1_000_000, 1_200_000, cache_dir=tmp_path
            )

        assert mock_get.call_count == 1
        assert second.genes["gene_name"].tolist() == first.genes["gene_name"].tolist()

    def test_failed_fetch_is_not_cached(self, tmp_path):
        """An outage must not poison the region with a permanent empty result."""
        import requests

        from pylocuszoom.exceptions import UCSCAPIError
        from pylocuszoom.reference_genes import get_genes_for_build
        from pylocuszoom.ucsc import ucsc_source

        with (
            patch("pylocuszoom._http.time.sleep"),
            patch(
                "pylocuszoom._http.requests.get",
                side_effect=requests.exceptions.ConnectionError("network down"),
            ),
            pytest.raises(UCSCAPIError),
        ):
            get_genes_for_build(
                ucsc_source("canFam3"), "1", 1_000_000, 1_200_000, cache_dir=tmp_path
            )

        with patch(
            "pylocuszoom._http.requests.get",
            return_value=ok_response(refseq_payload()),
        ):
            after = get_genes_for_build(
                ucsc_source("canFam3"), "1", 1_000_000, 1_200_000, cache_dir=tmp_path
            )
        assert after.genes["gene_name"].tolist() == ["NFATC1"]

    def test_exons_share_the_gene_request(self, tmp_path):
        """ncbiRefSeq rows carry exons, so one track request serves both."""
        from pylocuszoom.reference_genes import get_genes_for_build
        from pylocuszoom.ucsc import ucsc_source

        with patch(
            "pylocuszoom._http.requests.get",
            return_value=ok_response(refseq_payload()),
        ) as mock_get:
            genes, exons = get_genes_for_build(
                ucsc_source("canFam3"), "1", 1_000_000, 1_200_000, cache_dir=tmp_path
            )

        assert mock_get.call_count == 1
        assert genes["gene_name"].tolist() == ["NFATC1"]
        assert set(exons["gene_name"]) == {"NFATC1"}

    def test_two_genomes_do_not_share_an_entry(self, tmp_path):
        from pylocuszoom.reference_genes import get_genes_for_build
        from pylocuszoom.ucsc import ucsc_source

        with patch(
            "pylocuszoom._http.requests.get",
            return_value=ok_response(refseq_payload()),
        ) as mock_get:
            for genome in ("canFam3", "canFam4"):
                get_genes_for_build(
                    ucsc_source(genome), "1", 1_000_000, 1_200_000, cache_dir=tmp_path
                )

        assert mock_get.call_count == 2


class TestBuildRouting:
    """The build decides the source, and that decision is the whole policy."""

    @pytest.mark.parametrize(
        "build,expected",
        [
            ("canfam3.1", "canFam3"),
            ("CanFam3", "canFam3"),
            ("canfam4", "canFam4"),
            ("UU_Cfam_GSD_1.0", "canFam4"),
            ("felCat9", "felCat9"),
            ("Felis_catus_9.0", "felCat9"),
            ("ROS_Cfam_1.0", None),
            ("GRCh38", None),
            (None, None),
        ],
    )
    def test_source_selection(self, build, expected):
        from pylocuszoom.reference_genes import source_for

        source = source_for("canine", build)

        assert (source.cache_species if source.name == "ucsc" else None) == expected

    def test_retired_build_routes_to_ucsc(self, tmp_path):
        """A CanFam3.1 caller gets CanFam3.1 coordinates, not ROS_Cfam_1.0."""
        from pylocuszoom.reference_genes import get_genes_for_build, source_for

        with patch(
            "pylocuszoom._http.requests.get",
            return_value=ok_response(refseq_payload()),
        ):
            genes, _ = get_genes_for_build(
                source_for("canine", "canfam3.1"),
                "1",
                1_000_000,
                1_200_000,
                cache_dir=tmp_path,
            )

        assert genes["assembly"].tolist() == ["CanFam3.1"]
        assert genes.iloc[0]["start"] == 1027021

    def test_served_build_stays_on_ensembl(self, tmp_path):
        """A build Ensembl serves is not diverted to UCSC."""
        from pylocuszoom.reference_genes import get_genes_for_build, source_for

        with patch(
            "pylocuszoom._http.requests.get",
            return_value=ok_response(ros_cfam_gene_payload()),
        ):
            genes, _ = get_genes_for_build(
                source_for("canine", "ROS_Cfam_1.0"),
                "1",
                900_000,
                1_200_000,
                cache_dir=tmp_path,
            )

        assert genes["assembly"].tolist() == ["ROS_Cfam_1.0"]

    @pytest.mark.parametrize("chrom", [39, "39", "chr39"])
    def test_canine_plink_x_code_asks_ucsc_for_chr_x(self, chrom, tmp_path):
        """UCSC names the canine X chrX; asking for chr39 returns no genes."""
        from pylocuszoom.reference_genes import get_genes_for_build, source_for

        with patch(
            "pylocuszoom._http.requests.get",
            return_value=ok_response(refseq_payload()),
        ) as mock_get:
            genes, _ = get_genes_for_build(
                source_for("canine", "canfam3.1"),
                chrom,
                1_000_000,
                1_200_000,
                cache_dir=tmp_path,
            )

        assert mock_get.call_args.kwargs["params"]["chrom"] == "chrX"
        assert set(genes["chr"]) == {"39"}, "rows keep the caller's chromosome"

    def test_plotter_default_canine_build_reaches_ucsc(self):
        """The canine default is CanFam3.1, so auto_genes must land on UCSC."""
        from pylocuszoom import LocusZoomPlotter
        from pylocuszoom.reference_genes import source_for

        plotter = LocusZoomPlotter(species="canine", auto_genes=True)
        assert source_for(plotter.species, plotter.genome_build).cache_species == (
            "canFam3"
        )

    def test_plotter_fetches_in_its_own_build(self):
        """auto_genes fetches from the source its own build routes to."""
        from pylocuszoom import DisplayConfig, LocusZoomPlotter
        from pylocuszoom._gene_source import GeneAnnotations

        plotter = LocusZoomPlotter(species="canine", auto_genes=True)
        gwas = pd.DataFrame(
            {
                "chr": 1,
                "pos": [1_000_000, 1_050_000],
                "p_value": [0.5, 1e-6],
                "rs": ["a", "b"],
            }
        )

        with patch(
            "pylocuszoom.plotter.get_genes_for_build",
            return_value=GeneAnnotations(
                pd.DataFrame(columns=["chr", "start", "end", "gene_name", "assembly"]),
                pd.DataFrame(),
            ),
        ) as mock_fetch:
            plotter.plot(
                gwas,
                chrom=1,
                start=900_000,
                end=1_200_000,
                display=DisplayConfig(show_recombination=False),
            )

        source = mock_fetch.call_args.args[0]
        assert source.name == "ucsc"
        assert source.cache_species == "canFam3"
