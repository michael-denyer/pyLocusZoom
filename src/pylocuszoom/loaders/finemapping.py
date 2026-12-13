"""Fine-mapping result loaders: SuSiE, FINEMAP, CAVIAR, and PolyFun.

Every fine-mapping loader takes ``filepath`` plus ``cs_col`` (output column
name for a source-supplied credible set, default "cs"). Loaders preserve PIPs
and any reported set membership; they do not infer credible sets. Position
and membership columns are included only when supplied by the source.

Raises:
    LoaderValidationError: If the format's columns cannot be mapped or the
        mapped values fail the format's schema.
"""

from pathlib import Path
from typing import Union

import pandas as pd

from ..exceptions import LoaderValidationError
from ..finemapping import _normalize_credible_set_ids
from ..schemas import CAVIAR_LOAD, FINEMAPPING_LOAD
from ._engine import LoaderSpec, _load_tabular


def _membership_column(out_cols: dict[str, str]) -> str:
    """Protect variant roles even when a source omits the corresponding column."""
    name = out_cols["cs_col"]
    if name in {"pos", "pip", "rs", "chr"}:
        raise LoaderValidationError(f"cs_col={name!r} is reserved for variant data")
    return name


def _susie_cs(df: pd.DataFrame, out_cols: dict[str, str]) -> pd.DataFrame:
    """Standardize SuSiE credible set: -1 or NA (not in a set) become 0."""
    cs_col = _membership_column(out_cols)
    if cs_col in df.columns:
        ids = _normalize_credible_set_ids(df[cs_col], LoaderValidationError)
        df[cs_col] = ids.clip(lower=0).fillna(0).astype(int)
    return df


_SUSIE_SPEC = LoaderSpec(
    log_fmt="Loaded SuSiE file with {n} variants",
    read={"sep": "\t"},
    col_map={
        **dict.fromkeys(("pos", "position", "BP", "bp", "POS"), "pos"),
        **dict.fromkeys(("pip", "PIP", "posterior_prob", "prob"), "pip"),
        **dict.fromkeys(("cs", "CS", "credible_set", "cs_index", "L"), "cs_col"),
        **dict.fromkeys(("snp", "SNP", "variant_id", "rsid"), "rs"),
    },
    transform=_susie_cs,
    schema=FINEMAPPING_LOAD,
)


def load_susie(
    filepath: Union[str, Path],
    cs_col: str = "cs",
) -> pd.DataFrame:
    """Load SuSiE fine-mapping results.

    Supports both R susieR output (saved as TSV) and SuSiE-inf output. A
    credible set of -1 or NA (not in a set) becomes 0. See the module
    docstring for the shared fine-mapping arguments and return value.

    SuSiE output carries no chromosome column, so plot it with
    ``FinemappingInput(..., chrom_col=None)`` or add a ``chr`` column first.

    Example:
        >>> fm_df = load_susie("susie_results.tsv")
        >>> fig = plotter.plot_stacked(
        ...     [gwas_df],
        ...     chrom=1,
        ...     start=1_000_000,
        ...     end=2_000_000,
        ...     panels=PanelInputs(
        ...         finemapping=FinemappingInput(data=fm_df, chrom_col=None)
        ...     ),
        ... )
    """
    return _load_tabular(filepath, _SUSIE_SPEC, cs_col=cs_col)


def _finemap_cs(df: pd.DataFrame, out_cols: dict[str, str]) -> pd.DataFrame:
    """Keep unassigned FINEMAP rows missing in the integer assignment column."""
    cs_col = _membership_column(out_cols)
    if cs_col in df.columns:
        df[cs_col] = _normalize_credible_set_ids(df[cs_col], LoaderValidationError)
    return df


_FINEMAP_SPEC = LoaderSpec(
    log_fmt="Loaded FINEMAP file with {n} variants",
    read={"sep": r"\s+"},
    col_map={
        "position": "pos",
        "prob": "pip",
        "rsid": "rs",
        "chromosome": "chr",
        "cs": "cs_col",
    },
    transform=_finemap_cs,
    schema=FINEMAPPING_LOAD,
)


def load_finemap(
    filepath: Union[str, Path],
    cs_col: str = "cs",
) -> pd.DataFrame:
    """Load FINEMAP results (.snp output file).

    PIPs retain their input order. Credible-set membership is preserved if
    supplied, and otherwise omitted. See the module docstring for the shared
    fine-mapping arguments and return value.

    Example:
        >>> fm_df = load_finemap("results.snp")
    """
    return _load_tabular(filepath, _FINEMAP_SPEC, cs_col=cs_col)


_CAVIAR_SPEC = LoaderSpec(
    log_fmt="Loaded CAVIAR file with {n} variants",
    # CAVIAR .set files are headerless: SNP_ID Causal_Post_Prob.
    read={"sep": r"\s+", "header": None, "names": ["rs", "pip"]},
    schema=CAVIAR_LOAD,
)


def load_caviar(
    filepath: Union[str, Path],
    cs_col: str = "cs",
) -> pd.DataFrame:
    """Load CAVIAR results (.set output file).

    No credible set is inferred from the PIPs. CAVIAR carries no position, so
    merge a SNP annotation file to add ``pos`` before plotting.
    See the module docstring for the shared fine-mapping arguments and return
    value.
    """
    return _load_tabular(filepath, _CAVIAR_SPEC, cs_col=cs_col)


def _polyfun_cs(df: pd.DataFrame, out_cols: dict[str, str]) -> pd.DataFrame:
    """Normalize the credible-set column to non-null integers."""
    cs_col = _membership_column(out_cols)
    if cs_col in df.columns:
        ids = _normalize_credible_set_ids(df[cs_col], LoaderValidationError)
        df[cs_col] = ids.fillna(0).astype(int)
    return df


_POLYFUN_SPEC = LoaderSpec(
    log_fmt="Loaded PolyFun file with {n} variants",
    read={"sep": r"\s+"},
    col_map={
        "BP": "pos",
        "PIP": "pip",
        "SNP": "rs",
        "CHR": "chr",
        "CREDIBLE_SET": "cs_col",
        "cs": "cs_col",
    },
    transform=_polyfun_cs,
    schema=FINEMAPPING_LOAD,
)


def load_polyfun(
    filepath: Union[str, Path],
    cs_col: str = "cs",
) -> pd.DataFrame:
    """Load PolyFun/SuSiE fine-mapping results.

    See the module docstring for the shared fine-mapping arguments and return value.
    """
    return _load_tabular(filepath, _POLYFUN_SPEC, cs_col=cs_col)
