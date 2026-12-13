"""Exercise the live Ensembl annotation source with pytest -m integration."""

import pandas as pd
import pytest

from pylocuszoom import ValidationError
from pylocuszoom.ensembl import fetch_overlap_frames

pytestmark = pytest.mark.integration


def test_fetch_human_genes_real_api():
    """A BRCA2 exon must refer to the matching gene in the same response."""
    annotations = fetch_overlap_frames(
        "human", chrom="13", start=32315000, end=32400000
    )
    genes = annotations.genes
    assert isinstance(genes, pd.DataFrame)
    brca2 = genes.loc[genes["gene_name"] == "BRCA2", "gene_id"]
    assert not brca2.empty
    exons = annotations.exons
    assert exons["gene_id"].isin(brca2).any()
    assert exons["gene_id"].isin(genes["gene_id"]).all()


@pytest.mark.parametrize(
    "species,start,end",
    [("mouse", 10000000, 10500000), ("canine", 1000000, 1500000)],
)
def test_fetch_animal_genes_real_api(species, start, end):
    """A region may be empty but both frames must retain their columns."""
    annotations = fetch_overlap_frames(species, chrom="1", start=start, end=end)
    for frame in (annotations.genes, annotations.exons):
        assert isinstance(frame, pd.DataFrame)
        assert {"chr", "start", "end", "gene_id"} <= set(frame.columns)


def test_region_size_validation():
    """Reject regions larger than 5 Mb before calling the service."""
    with pytest.raises(ValidationError, match="5Mb"):
        fetch_overlap_frames("human", chrom="1", start=1000000, end=10000000)
