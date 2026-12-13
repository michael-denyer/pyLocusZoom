"""eQTL result loaders: GTEx, the eQTL Catalogue, and MatrixEQTL.

Every eQTL loader takes ``filepath`` plus an optional ``gene`` to filter to,
and returns a DataFrame with columns pos, p_value, gene, effect_size,
and chr where the input supplies chromosome coordinates.

Raises:
    LoaderValidationError: If the format's columns cannot be mapped or the
        mapped values fail the format's schema.
"""

from pathlib import Path
from typing import Optional, Union

import pandas as pd

from .._data import absolute_positions
from ..exceptions import LoaderValidationError
from ..schemas import EQTL_LOAD, MATRIXEQTL_LOAD
from ..utils import normalize_chrom_series
from ._engine import LoaderSpec, _load_tabular


def _gtex_coordinates(df: pd.DataFrame, out_cols: dict[str, str]) -> pd.DataFrame:
    """Retain chromosome and absolute position encoded in GTEx variant IDs."""
    if "variant_id" in df.columns:
        coordinates = (
            df["variant_id"]
            .astype("string")
            .str.extract(r"^([^_\s]+)_(\d+)_[^_]+_[^_]+_[^_]+$")
        )
        if coordinates.isna().any(axis=None):
            raise LoaderValidationError(
                "GTEx variant_id must encode chromosome_position_ref_alt_build"
            )
        chrom = normalize_chrom_series(coordinates[0])
        if chrom.eq("").any():
            raise LoaderValidationError("GTEx variant_id is missing its chromosome")
        position = absolute_positions(
            coordinates[1], "variant_id", error_class=LoaderValidationError
        )
        if (
            "chr" in df
            and not normalize_chrom_series(df["chr"]).eq(chrom).fillna(False).all()
        ):
            raise LoaderValidationError("GTEx variant_id conflicts with 'chr'")
        for name in ("pos", "POS"):
            if name in df:
                supplied = absolute_positions(
                    df[name],
                    f"variant_id and {name}",
                    error_class=LoaderValidationError,
                )
                if not supplied.eq(position).all():
                    raise LoaderValidationError(
                        f"GTEx variant_id conflicts with {name!r}"
                    )
        # The loader normalizes the chromosome once after the transform.
        df["chr"] = coordinates[0]
        df["pos"] = position
    elif "pos" not in df.columns and "POS" in df.columns:
        df = df.rename(columns={"POS": "pos"})
    return df


_GTEX_SPEC = LoaderSpec(
    log_fmt="Loaded GTEx eQTL file with {n} associations",
    read={"sep": "\t"},
    col_candidates={
        "p_value": ("pval_nominal", "p_value", "pvalue", "P"),
        "gene": ("gene", "gene_id", "gene_name", "phenotype_id"),
        "effect_size": ("slope", "beta", "effect_size"),
    },
    transform=_gtex_coordinates,
    clean_chrom=True,
    gene_filter="contains",
    schema=EQTL_LOAD,
)


def load_gtex_eqtl(
    filepath: Union[str, Path],
    gene: Optional[str] = None,
) -> pd.DataFrame:
    """Load GTEx eQTL significant pairs format.

    Derives chromosome and absolute position from the variant_id. Relative
    ``tss_distance`` alone is not an absolute coordinate and is rejected.
    ``gene`` matches as a substring against the available gene identifiers.
    See the module docstring for the shared eQTL loader arguments and return value.

    Example:
        >>> eqtl_df = load_gtex_eqtl("GTEx_Analysis.signif_pairs.txt.gz", gene="BRCA1")
    """
    return _load_tabular(filepath, _GTEX_SPEC, gene=gene)


_EQTL_CATALOGUE_SPEC = LoaderSpec(
    log_fmt="Loaded eQTL Catalogue file with {n} associations",
    read={"sep": "\t"},
    col_map={
        "position": "pos",
        "pvalue": "p_value",
        "gene_id": "gene",
        "beta": "effect_size",
        "chromosome": "chr",
    },
    gene_filter="contains",
    schema=EQTL_LOAD,
)


def load_eqtl_catalogue(
    filepath: Union[str, Path],
    gene: Optional[str] = None,
) -> pd.DataFrame:
    """Load eQTL Catalogue format.

    See the module docstring for the shared eQTL loader arguments and return value.
    """
    return _load_tabular(filepath, _EQTL_CATALOGUE_SPEC, gene=gene)


_MATRIXEQTL_SPEC = LoaderSpec(
    log_fmt="Loaded MatrixEQTL file with {n} associations",
    read={"sep": "\t"},
    col_map={
        "SNP": "rs",
        "gene": "gene",
        "p-value": "p_value",
        "pvalue": "p_value",
        "beta": "effect_size",
        "t-stat": "t_stat",
    },
    gene_filter="exact",
    schema=MATRIXEQTL_LOAD,
)


def load_matrixeqtl(
    filepath: Union[str, Path],
    gene: Optional[str] = None,
) -> pd.DataFrame:
    """Load MatrixEQTL output format.

    ``gene`` matches exactly here, unlike the substring match the other eQTL
    loaders use. MatrixEQTL carries no position, so merge a SNP annotation
    file to add ``pos`` before plotting. See the module docstring for the
    shared eQTL loader arguments and return value.
    """
    return _load_tabular(filepath, _MATRIXEQTL_SPEC, gene=gene)
