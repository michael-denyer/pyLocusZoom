"""Manhattan plot data preparation and chromosome ordering."""

from dataclasses import dataclass
from math import ulp
from typing import Mapping, Sequence, Tuple, Union

import colorcet as cc
import numpy as np
import pandas as pd

from ._data import absolute_positions, prepare_pvalue_data
from ._plotter_utils import CHROMOSOME_GAP
from .config import GenomeWideConfig, GenomeWideStyle
from .exceptions import ValidationError
from .schemas import (
    Canonical,
    genomewide_coordinate_spec,
    gwas_plot_spec,
    qq_weight_spec,
)
from .species import Species, resolve_species
from .utils import _unused_column_name, normalize_chrom, normalize_chrom_series
from .validation import check, resolve_column

# The projected frame's name for the caller's GenomeWideConfig.weight_col.
QQ_WEIGHT_COL = "_qq_weight"

# Even interactive backends must be able to distinguish adjacent bases.
_MAX_EXACT_X = 2**53 - 1

ALL_PVALUES_INVALID = (
    "All rows have invalid p-values in column '{p_col}' "
    "(NaN, negative, or > 1). Cannot create plot."
)


def get_chromosome_order(
    species: str | Species | None = None,
    custom_order: list[str] | None = None,
) -> list[str]:
    """Get chromosome order for a species.

    Args:
        species: Species name, alias or record carrying a built-in order.
        custom_order: Custom chromosome order (overrides species).

    Returns:
        List of chromosome names in display order.

    Raises:
        ValidationError: If neither species nor custom_order is provided, or
            the species is unknown or has no built-in chromosome order.
    """
    if custom_order is not None:
        return custom_order
    record = resolve_species(species)
    if record is None:
        raise ValidationError(
            "No chromosome order: pass a species, or custom_chrom_order in "
            "GenomeWideConfig"
        )
    if not record.chromosomes:
        raise ValidationError(
            f"No built-in chromosome order for species {record.key!r}; "
            f"pass custom_chrom_order in GenomeWideConfig."
        )
    return list(record.chromosomes)


def get_chromosome_colors(
    n_chromosomes: int, palette: Sequence[str] | None = None
) -> list[str]:
    """Get perceptually distinct colors for chromosomes.

    Uses a colorcet glasbey palette for good visual separation with
    saturated colors, unless the caller names one.

    Args:
        n_chromosomes: Number of chromosomes to color.
        palette: Colours to cycle through instead of the default.

    Returns:
        List of hex color strings.
    """
    if palette is None:
        palette = cc.b_glasbey_bw_minc_20_maxl_70
    return [palette[i % len(palette)] for i in range(n_chromosomes)]


@dataclass(frozen=True)
class GenomeLayout:
    """Where each chromosome sits on a shared Manhattan x axis.

    Every frame drawn against one layout puts a given ``(chrom, pos)`` at the
    same x, which is what lets a Miami or stacked figure share x limits and one
    set of ticks.

    Attributes:
        order: Chromosomes in display order, including any the frames do not
            carry. A chromosome's colour is its position in this list.
        offsets: X coordinate of each chromosome's first base. Only the
            chromosomes the frames carry appear.
        max_positions: Largest plotted position on each chromosome in
            ``offsets``, which is where its extent on the axis ends.
        colors: Hex colour per chromosome in ``order``.
        centers: Mean x of the points on each chromosome, its tick position.
        x_limits: Padded x span covering every point in every frame.
        total_length: X coordinate one gap past the last chromosome's end.
    """

    order: Tuple[str, ...]
    offsets: Mapping[str, int]
    max_positions: Mapping[str, int]
    colors: Mapping[str, str]
    centers: Mapping[str, float]
    x_limits: Tuple[float, float]
    total_length: int

    @property
    def tick_labels(self) -> list[str]:
        """Return the label of every chromosome that carries data."""
        return [chrom for chrom in self.order if chrom in self.centers]

    @property
    def tick_positions(self) -> list[float]:
        """Return the tick position of every chromosome that carries data."""
        return [self.centers[chrom] for chrom in self.tick_labels]

    @classmethod
    def from_frames(
        cls,
        frames: Sequence[pd.DataFrame],
        *,
        chrom_col: str,
        pos_col: str,
        order: Sequence[str],
        gap: int = CHROMOSOME_GAP,
        palette: Sequence[str] | None = None,
    ) -> "GenomeLayout":
        """Lay out the genome axis once for every frame that shares it.

        Args:
            frames: Plottable rows with normalized chromosomes and integer positions.
            chrom_col: Column name for chromosome.
            pos_col: Column name for position.
            order: Display order of the known chromosomes. Chromosomes the
                frames carry but this order omits are appended sorted.
            gap: Base pairs between one chromosome's end and the next's start.
            palette: Chromosome colours, or None for the default palette.

        Returns:
            The shared layout.

        Raises:
            ValidationError: If the gap or a cumulative position exceeds the
                exact integer range of the drawing backends.
        """
        if not 0 <= gap <= _MAX_EXACT_X:
            raise ValidationError(f"chrom_gap must be between 0 and {_MAX_EXACT_X}")
        pooled = pd.concat(
            [frame[[chrom_col, pos_col]] for frame in frames], ignore_index=True
        )
        chromosomes = pooled[chrom_col].astype(str)
        positions = pooled[pos_col]
        # Use Python integers if a chromosome's total could overflow int64.
        if int(positions.max()) * len(positions) > np.iinfo(np.int64).max:
            positions = positions.astype(object)
        summary = positions.groupby(chromosomes, sort=False).agg(
            ["min", "max", "sum", "size"]
        )
        full_order = tuple(order) + tuple(sorted(set(summary.index) - set(order)))
        present = [chrom for chrom in full_order if chrom in summary.index]

        offsets: dict[str, int] = {}
        max_positions: dict[str, int] = {}
        centers: dict[str, float] = {}
        cumulative = 0
        for chrom, _, maximum, total, size in summary.loc[present].itertuples(
            name=None
        ):
            if cumulative + maximum > _MAX_EXACT_X:
                raise ValidationError(
                    f"Chromosome {chrom!r} has a cumulative position above "
                    f"{_MAX_EXACT_X}. Check positions and chrom_gap."
                )
            offsets[chrom] = cumulative
            max_positions[chrom] = maximum
            # Divide only once, matching the mean of all shifted observations.
            centers[chrom] = (total + cumulative * size) / size
            cumulative += maximum + gap

        x_min = int(summary.at[present[0], "min"])
        x_max = cumulative - gap
        span = x_max - x_min
        # Keep the padding representable even for adjacent bases near the limit.
        padding = max(span * 0.01, ulp(x_max)) if span else max(gap / 2, 1)
        return cls(
            order=full_order,
            offsets=offsets,
            max_positions=max_positions,
            colors=dict(
                zip(full_order, get_chromosome_colors(len(full_order), palette))
            ),
            centers=centers,
            x_limits=(x_min - padding, x_max + padding),
            total_length=cumulative,
        )


@dataclass(frozen=True)
class CategoryLayout:
    """Where each category sits on a categorical (PheWAS-style) x axis.

    Attributes:
        order: Categories in display order.
        colors: Hex colour per category.
    """

    order: Tuple[str, ...]
    colors: Mapping[str, str]

    @property
    def x_limits(self) -> Tuple[float, float]:
        """Return the x span, half a slot either side of the categories."""
        return (-0.5, len(self.order) - 0.5)

    @property
    def tick_labels(self) -> list[str]:
        """Return one label per category."""
        return list(self.order)

    @property
    def tick_positions(self) -> list[float]:
        """Return one tick per category, at its slot index."""
        return [float(index) for index in range(len(self.order))]


PanelLayout = Union[GenomeLayout, CategoryLayout]


@dataclass(frozen=True)
class PreparedManhattan:
    """One frame laid out for a Manhattan-style panel, with its layout.

    ``frame`` carries ``neglog10p``, ``x_col`` (the x each point
    is drawn at) and ``group_col`` (the chromosome or category that colours
    it), and ``weight_col`` names its QQ weight column, or is None when it
    has none. ``layout`` is the one every frame prepared in the same call shares,
    so a given point lands at the same x in all of them.
    """

    frame: pd.DataFrame
    layout: PanelLayout
    x_col: str
    group_col: str
    weight_col: str | None = None


def prepare_genomewide_frames(
    dfs: Sequence[pd.DataFrame],
    config: GenomeWideConfig,
    *,
    species: Species | None,
    rs_col: str | None = None,
    style: GenomeWideStyle = GenomeWideStyle(),
) -> list[PreparedManhattan]:
    """Validate each frame against ``config`` and lay them out on one genome.

    The boundary for the genome-wide families. Every frame is checked for
    the chromosome, position and p-value columns the config names (and
    ``rs_col`` when given) before any of them is filtered. The rows that
    survive p-value filtering must carry finite positive integer positions.
    Every rule runs on the caller's own column names; only then is a frame
    projected onto the canonical columns, with its chromosome names
    normalised, and laid out.

    Every returned value carries the same :class:`GenomeLayout`, so a given
    ``(chrom, pos)`` lands at the same x in all of them. Pass a one-element
    list for a single panel.

    Args:
        dfs: GWAS results DataFrames, in panel order.
        config: Column names and chromosome order.
        species: Species whose chromosome order lays the axis out, unless
            ``config.custom_chrom_order`` overrides it.
        rs_col: SNP id column to require as well, or None.
        style: Supplies the chromosome gap and palette of the layout.

    Returns:
        One prepared value per input, in the same order, each carrying the
        canonical ``chr``, ``pos`` and ``p_value`` columns (and ``rs`` when
        ``rs_col`` is given, ``_qq_weight`` when ``config.weight_col`` is)
        and the columns ``_cumulative_pos`` and ``neglog10p``.

    Raises:
        ValidationError: If a frame is empty or lacks a named column, if no
            p-value in a frame survives, if a surviving position is not a
            finite positive integer, if a weight in
            ``config.weight_col`` is null, non-numeric, or not positive and
            finite, or if neither the species nor ``config.custom_chrom_order``
            names a chromosome order.
    """
    for df in dfs:
        check(
            df,
            gwas_plot_spec(
                config.pos_col, config.p_col, rs_col, chrom_col=config.chrom_col
            ),
        )
        if config.weight_col is not None:
            check(df, qq_weight_spec(config.weight_col))
    custom_order = config.custom_chrom_order
    order = get_chromosome_order(
        species,
        None
        if custom_order is None
        else [normalize_chrom(chrom) for chrom in custom_order],
    )
    # One column may fill two roles, so each is selected once.
    named = list(
        dict.fromkeys(
            col
            for col in (
                config.chrom_col,
                config.pos_col,
                config.p_col,
                rs_col,
                config.weight_col,
            )
            if col is not None
        )
    )
    # A frame may name one of its own columns "neglog10p", so the transformed
    # column takes a name none of them has until the projection.
    neglog_col = _unused_column_name(pd.Index(named), "neglog10p")
    plottable = [
        prepare_pvalue_data(
            df[named],
            config.p_col,
            "genome-wide",
            out_col=neglog_col,
            on_empty=ALL_PVALUES_INVALID.format(p_col=config.p_col),
        )
        for df in dfs
    ]
    # Rows dropped for their p-value are never laid out, so only the
    # survivors' coordinates are checked.
    for frame in plottable:
        check(frame, genomewide_coordinate_spec(config.pos_col, config.chrom_col))
    chrom_col, pos_col = Canonical.CHROM, Canonical.POS
    filtered = []
    for frame in plottable:
        roles = {
            chrom_col: normalize_chrom_series(frame[config.chrom_col]),
            pos_col: absolute_positions(
                frame[config.pos_col], config.pos_col, allow_strings=False
            ),
            Canonical.P: frame[config.p_col],
        }
        if rs_col is not None:
            roles[Canonical.RS] = frame[rs_col]
        if config.weight_col is not None:
            roles[QQ_WEIGHT_COL] = frame[config.weight_col]
        roles["neglog10p"] = frame[neglog_col]
        filtered.append(pd.DataFrame(roles))
    layout = GenomeLayout.from_frames(
        filtered,
        chrom_col=chrom_col,
        pos_col=pos_col,
        order=order,
        gap=style.chrom_gap,
        palette=style.palette,
    )
    return [
        PreparedManhattan(
            _apply_genome_layout(frame, chrom_col, pos_col, layout),
            layout,
            x_col="_cumulative_pos",
            group_col=chrom_col,
            weight_col=None if config.weight_col is None else QQ_WEIGHT_COL,
        )
        for frame in filtered
    ]


def _apply_genome_layout(
    result: pd.DataFrame,
    chrom_col: str,
    pos_col: str,
    layout: GenomeLayout,
) -> pd.DataFrame:
    """Place one filtered frame on the shared genome axis."""
    x = result[chrom_col].map(layout.offsets) + result[pos_col]
    result["_cumulative_pos"] = x
    # X already orders the chromosomes. Keep ties in input order, including
    # when source index labels repeat or share a name with a plotted column.
    return result.iloc[x.to_numpy().argsort(kind="stable")]


def prepare_categorical_data(
    df: pd.DataFrame,
    category_col: str,
    p_col: str = Canonical.P,
    category_order: list[str] | None = None,
    palette: Sequence[str] | None = None,
) -> PreparedManhattan:
    """Prepare DataFrame for categorical Manhattan plot (PheWAS-style).

    Args:
        df: Results DataFrame with categories and p-values.
        category_col: Column name for category.
        p_col: Column name for p-value.
        category_order: Custom category order. Observed groups omitted from it
            are appended, sorted by label. Missing values form "Uncategorised".
        palette: Category colours, or None for the default palette.

    Returns:
        The frame with ``p_value``, ``_cat_str``, ``_cat_idx``, ``_x_pos`` and
        ``neglog10p`` columns, and its :class:`CategoryLayout`.
    """
    resolve_column(df, category_col, parameter="category_col")
    resolve_column(df, p_col, parameter="p_col")

    # Project before scoring so category text survives even if it doubles as p.
    roles = {"_cat_str": df[category_col], Canonical.P: df[p_col]}
    result = prepare_pvalue_data(
        pd.DataFrame(roles),
        Canonical.P,
        "genome-wide",
        on_empty=ALL_PVALUES_INVALID.format(p_col=p_col),
    )

    result["_cat_str"] = (
        result["_cat_str"]
        .astype(object)
        .map(lambda value: "Uncategorised" if pd.isna(value) else str(value))
    )
    observed = set(result["_cat_str"])
    # An explicit order sets priority, but never hides observed groups.
    ordered = list(dict.fromkeys(str(value) for value in category_order or ()))
    category_order = ordered + sorted(observed - set(ordered))
    cat_to_idx = {cat: i for i, cat in enumerate(category_order)}
    result["_cat_idx"] = result["_cat_str"].map(cat_to_idx)

    # Use category index as x position (with jitter for multiple points per category)
    rng = np.random.default_rng(42)  # Local RNG for reproducible jitter
    result["_x_pos"] = result["_cat_idx"] + rng.uniform(-0.3, 0.3, size=len(result))

    layout = CategoryLayout(
        order=tuple(category_order),
        colors=dict(
            zip(category_order, get_chromosome_colors(len(category_order), palette))
        ),
    )
    return PreparedManhattan(result, layout, x_col="_x_pos", group_col="_cat_str")
