"""The column contract for every DataFrame family, as ``ColumnSpec`` values.

Each contract is a value a caller hands to :func:`validation.check`: a
constant where the column names are fixed, a builder where they are the
caller's. The ``*_LOAD`` contracts are the strict tier a loader applies to a
file it just parsed; the ``*_plot_spec`` builders are the permissive tier a
plotter applies to a frame the caller assembled. The split is deliberate:
tightening the plot tier would reject input that plots correctly today.
"""

from dataclasses import replace
from sys import float_info
from typing import Optional

from .exceptions import (
    EQTLValidationError,
    FinemappingValidationError,
    ForestValidationError,
    LoaderValidationError,
    PheWASValidationError,
)
from .validation import Column, ColumnSpec


class Canonical:
    """The column names every loader emits and every plotter defaults to.

    One vocabulary across the package: the GWAS, gene-annotation,
    fine-mapping and eQTL families all name their chromosome ``chr`` and
    their position ``pos``, and every family carrying a single p-value names
    it ``p_value``. A colocalization frame is the one exception, because it
    merges two p-value columns and cannot spell both of them the same way.
    """

    CHROM = "chr"
    POS = "pos"
    P = "p_value"
    RS = "rs"


def gwas_load_spec(
    pos_col: str = Canonical.POS, p_col: str = Canonical.P
) -> ColumnSpec:
    """Return the strict contract for a GWAS file a loader just parsed."""
    return ColumnSpec(
        name="GWAS",
        columns=(Column(p_col, "pvalue"), Column(pos_col, "position")),
        error_class=LoaderValidationError,
    )


def gwas_plot_spec(
    pos_col: str = Canonical.POS,
    p_col: str = Canonical.P,
    rs_col: Optional[str] = None,
    chrom_col: Optional[str] = None,
) -> ColumnSpec:
    """Return the plot-time contract for a GWAS frame the caller assembled.

    Args:
        pos_col: Column name for position.
        p_col: Column name for p-values.
        rs_col: Column name for SNP ids, required when given.
        chrom_col: Column name for chromosome, required when given.
    """
    named = (pos_col, p_col, rs_col, chrom_col)
    return ColumnSpec(
        name="gwas_df",
        columns=tuple(Column(col) for col in named if col is not None),
        non_empty=True,
    )


def genomewide_coordinate_spec(pos_col: str, chrom_col: str) -> ColumnSpec:
    """Return the coordinate contract for the rows a genome-wide plot draws.

    Stricter than the rest of the plot tier because the genome axis adds each
    position to its chromosome's offset: a position below 1 can land on or
    left of the previous chromosome's last point, and a null one has no x.

    Args:
        pos_col: Column name for position.
        chrom_col: Column name for chromosome.
    """
    return ColumnSpec(
        name="gwas_df",
        columns=(
            Column(pos_col, "numeric", nullable=False, low=1),
            Column(chrom_col, nullable=False),
        ),
    )


def qq_weight_spec(weight_col: str) -> ColumnSpec:
    """Return the contract for a QQ weight column.

    A weight counts the tests a row stands for, so it must be a positive,
    finite number on every row.

    Args:
        weight_col: Column name for the weight.
    """
    return ColumnSpec(
        name="gwas_df",
        columns=(
            Column(
                weight_col,
                "numeric",
                nullable=False,
                low=0,
                high=float("inf"),
                exclusive=True,
            ),
        ),
    )


GENES_LOAD = ColumnSpec(
    name="Gene annotation",
    columns=(
        Column(Canonical.CHROM),
        Column("start", "numeric", nullable=False, low=0),
        Column("end", "numeric", nullable=False),
        Column("gene_name"),
    ),
    ordering=(("start", "end"),),
    error_class=LoaderValidationError,
)

BED_LOAD = replace(
    GENES_LOAD,
    name="BED",
    columns=(
        Column(Canonical.CHROM),
        Column("start", "whole", nullable=False, low=0),
        Column("end", "whole", nullable=False),
        Column("gene_name"),
    ),
)

# A row with end < start is rejected, not swapped: the gene row layout and the
# band drawing read it differently, and it signals a wrong column mapping.
GENES_PLOT = ColumnSpec(
    name="genes_df",
    columns=(
        Column(Canonical.CHROM),
        Column("start"),
        Column("end"),
        Column("gene_name"),
        Column("gene_id", required=False),
        Column("strand", required=False),
    ),
    ordering=(("start", "end"),),
)

EXONS_PLOT = replace(GENES_PLOT, name="exons_df")

# Leave two orders of magnitude for axis padding and tick generation beyond the
# data range. A finite axis limit alone does not guarantee finite tick values.
_MAX_RECOMBINATION_RATE = float_info.max / 100

RECOMBINATION_PLOT = ColumnSpec(
    name="recomb_df",
    columns=(
        Column(Canonical.POS, "finite", nullable=False),
        Column(
            "rate",
            "finite",
            low=-_MAX_RECOMBINATION_RATE,
            high=_MAX_RECOMBINATION_RATE,
        ),
    ),
)

_POSITION = Column(Canonical.POS, "position")
_OPTIONAL_POSITION = replace(_POSITION, required=False)
_EQTL = (Column(Canonical.P, "pvalue"), Column("gene"))
_PIP = Column("pip", "numeric", nullable=False, low=0, high=1)

EQTL_LOAD = ColumnSpec(
    name="eQTL",
    columns=(*_EQTL, _POSITION),
    error_class=LoaderValidationError,
)

MATRIXEQTL_LOAD = replace(EQTL_LOAD, columns=(*_EQTL, _OPTIONAL_POSITION))


def eqtl_plot_spec(
    pos_col: str = Canonical.POS, p_col: str = Canonical.P
) -> ColumnSpec:
    """Return the plot-time contract for an eQTL frame."""
    return ColumnSpec(
        name="eQTL DataFrame",
        columns=(
            Column(pos_col),
            Column(p_col),
            Column("gene", required=False),
            Column("effect_size", required=False),
        ),
        error_class=EQTLValidationError,
    )


FINEMAPPING_LOAD = ColumnSpec(
    name="Fine-mapping",
    columns=(_PIP, _POSITION),
    error_class=LoaderValidationError,
)

CAVIAR_LOAD = replace(FINEMAPPING_LOAD, columns=(_PIP, _OPTIONAL_POSITION))


def finemapping_plot_spec(
    pos_col: str = Canonical.POS, pip_col: str = "pip"
) -> ColumnSpec:
    """Return the plot-time contract for a fine-mapping frame."""
    return ColumnSpec(
        name="Fine-mapping DataFrame",
        columns=(Column(pos_col), Column(pip_col, "numeric", low=0, high=1)),
        error_class=FinemappingValidationError,
    )


def phewas_plot_spec(
    phenotype_col: str = "phenotype", p_col: str = Canonical.P
) -> ColumnSpec:
    """Return the contract for a PheWAS frame.

    The p-values themselves are checked by the ``"phewas"`` row of
    ``_data.P_VALUE_POLICY``, and the category column is optional, so this
    contract rules only on the two columns' presence.
    """
    return ColumnSpec(
        name="PheWAS DataFrame",
        columns=(Column(phenotype_col), Column(p_col)),
        error_class=PheWASValidationError,
    )


def forest_plot_spec(
    study_col: str = "study",
    effect_col: str = "effect",
    ci_lower_col: str = "ci_lower",
    ci_upper_col: str = "ci_upper",
) -> ColumnSpec:
    """Return the contract for a forest-plot frame."""
    return ColumnSpec(
        name="Forest plot DataFrame",
        columns=(
            Column(study_col),
            Column(effect_col, "numeric"),
            Column(ci_lower_col, "numeric"),
            Column(ci_upper_col, "numeric"),
        ),
        ordering=(
            (ci_lower_col, effect_col),
            (effect_col, ci_upper_col),
            (ci_lower_col, ci_upper_col),
        ),
        error_class=ForestValidationError,
    )


def coloc_plot_spec(name: str, pos_col: str, p_col: str) -> ColumnSpec:
    """Return the contract for one colocalization source frame.

    Args:
        name: The frame's name in error messages, e.g. "GWAS DataFrame".
        pos_col: Column name for genomic positions.
        p_col: Column name for p-values, whose values the ``"coloc"`` row of
            ``_data.P_VALUE_POLICY`` checks.
    """
    return ColumnSpec(name=name, columns=(Column(pos_col, "numeric"), Column(p_col)))
