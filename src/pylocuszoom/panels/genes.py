"""The gene-track panel: gene bodies, exons, strand arrows, and labels."""

import warnings
from collections import defaultdict
from dataclasses import dataclass, replace
from typing import Any, Iterable, Optional, Tuple

import pandas as pd

from ..backends.base import PlotBackend
from ..colors import GENE_LABEL_COLOR, STRAND_COLORS
from ..config import RegionConfig
from ..exceptions import ValidationError
from ..gene_track import (
    EXON_HEIGHT,
    GENE_AREA,
    INTRON_HEIGHT,
    ROW_HEIGHT,
    assign_gene_positions,
    compute_arrow_geometry,
    filter_genes_by_region,
)
from ..schemas import EXONS_PLOT, GENES_PLOT
from ..validation import check


@dataclass(frozen=True)
class _GeneRow:
    """A gene in genomic coordinates, with its own stacking row and exon spans."""

    name: str
    start: int
    end: int
    strand: str
    row: int
    exons: tuple[tuple[int, int], ...] = ()

    def contains_exon(self, start: int, end: int, strand: str) -> bool:
        """Report whether an exon span lies within this gene on a compatible strand."""
        if strand in ("+", "-") and self.strand in ("+", "-") and strand != self.strand:
            return False
        return self.start <= start and end <= self.end


def _text(record: Any, column: str) -> str:
    value = getattr(record, column, "")
    if not pd.api.types.is_scalar(value):
        raise ValidationError(
            f"Expected one value per row for {column!r} in gene annotations"
        )
    return "" if pd.isna(value) else str(value)


def _position(value: Any) -> Any:
    """Return a whole-number coordinate as an int, and any other value unchanged."""
    return int(value) if float(value).is_integer() else value


def _records(frame: pd.DataFrame) -> Iterable[Any]:
    """Iterate rows as namedtuples, which pandas types as plain tuples."""
    return frame.itertuples(index=False)


def _gene_rows(
    genes: pd.DataFrame, exons: Optional[pd.DataFrame], region: RegionConfig
) -> list[_GeneRow]:
    """Build one row per gene and attach each exon to the gene that contains it."""
    positions = assign_gene_positions(genes, region.start, region.end)
    rows = []
    by_id: dict[str, list[int]] = defaultdict(list)
    by_name: dict[str, list[int]] = defaultdict(list)
    for gene, position in zip(_records(genes), positions, strict=True):
        row = _GeneRow(
            _text(gene, "gene_name"),
            int(gene.start),
            int(gene.end),
            _text(gene, "strand"),
            position,
        )
        if row.name:
            by_name[row.name].append(len(rows))
        if gene_id := _text(gene, "gene_id"):
            by_id[gene_id].append(len(rows))
        rows.append(row)

    if exons is None:
        return rows
    spans: list[list[tuple[int, int]]] = [[] for _ in rows]
    unmatched = []
    for exon in _records(exons):
        parent = _text(exon, "gene_id")
        name = _text(exon, "gene_name")
        strand = _text(exon, "strand")
        # Filtering can hide every ID in the window, but cannot change the
        # source schema or make a different, same-named gene the parent.
        candidates = (
            by_id.get(parent, [])
            if parent and "gene_id" in genes.columns
            else by_name.get(name, [])
        )
        matches = [
            i for i in candidates if rows[i].contains_exon(exon.start, exon.end, strand)
        ]
        span = f"{_position(exon.start)}-{_position(exon.end)}"
        if len(matches) > 1:
            raise ValidationError(
                f"exons_df: exon {span} matches multiple genes "
                f"named {name!r}. Supply a unique gene_id in both frames."
            )
        if matches:
            spans[matches[0]].append(
                (max(int(exon.start), region.start), min(int(exon.end), region.end))
            )
        else:
            unmatched.append(f"{span} for {parent or name!r}")
    if unmatched:
        warnings.warn(
            f"exons_df: no gene in genes_df matches {len(unmatched)} exon(s), "
            f"including {unmatched[0]}, so they are not drawn. Match gene_id, "
            "or gene_name with a containing span and the same strand.",
            UserWarning,
            stacklevel=6,
        )
    return [replace(row, exons=tuple(found)) for row, found in zip(rows, spans)]


@dataclass(frozen=True)
class GenePanel:
    """Gene rows and their exon bands in drawing order."""

    genes: list[_GeneRow]
    region: RegionConfig
    height: float

    @classmethod
    def from_genes(
        cls,
        genes_df: pd.DataFrame,
        region: RegionConfig,
        exons_df: Optional[pd.DataFrame],
    ) -> "GenePanel":
        """Filter genes to the region and lay them out in non-overlapping rows.

        Raises:
            ValidationError: If either frame lacks a chr, start, end or
                gene_name column, has a row with end before start, or an exon
                has more than one possible parent.
        """
        check(genes_df, GENES_PLOT)
        if exons_df is not None and not exons_df.empty:
            check(exons_df, EXONS_PLOT)
        genes = filter_genes_by_region(
            genes_df, region.chrom, region.start, region.end
        ).sort_values("start")
        exons = (
            filter_genes_by_region(exons_df, region.chrom, region.start, region.end)
            if exons_df is not None and not exons_df.empty
            else None
        )
        rows = _gene_rows(genes, exons, region)
        return cls(
            genes=rows,
            region=region,
            height=1.0 + max((gene.row for gene in rows), default=0) * 0.5,
        )

    def draw(self, backend: PlotBackend, ax: Any) -> None:
        """Draw gene bodies, exons, strand arrows, and labels for the region."""
        start, end = self.region.start, self.region.end

        backend.set_xlim(ax, start, end)
        backend.set_ylabel(ax, "", fontsize=10)
        backend.hide_yaxis(ax)

        if not self.genes:
            backend.set_ylim(ax, 0, 1)
            backend.add_text(
                ax,
                (start + end) / 2,
                0.5,
                "No genes",
                fontsize=9,
                ha="center",
                va="center",
                color="grey",
            )
            return

        max_row = max(gene.row for gene in self.genes)
        bottom_margin = EXON_HEIGHT / 2 + 0.02
        backend.set_ylim(ax, -bottom_margin, max_row * ROW_HEIGHT + GENE_AREA + 0.05)

        region_width = end - start

        for gene in self.genes:
            gene_start = max(gene.start, start)
            gene_end = min(gene.end, end)
            strand = gene.strand if gene.strand in ("+", "-") else None
            gene_col = STRAND_COLORS.get(strand, STRAND_COLORS[None])

            y_gene = gene.row * ROW_HEIGHT + 0.05

            if gene.exons:
                _gene_band(
                    backend,
                    ax,
                    (gene_start, gene_end),
                    y_gene,
                    INTRON_HEIGHT,
                    gene_col,
                    1,
                )
                for span in gene.exons:
                    _gene_band(backend, ax, span, y_gene, EXON_HEIGHT, gene_col, 2)
            else:
                _gene_band(
                    backend,
                    ax,
                    (gene_start, gene_end),
                    y_gene,
                    EXON_HEIGHT,
                    gene_col,
                    2,
                )

            if strand is not None:
                _draw_strand_arrows(
                    backend, ax, strand, gene_start, gene_end, y_gene, region_width
                )

            if gene.name:
                backend.add_text(
                    ax,
                    (gene_start + gene_end) / 2,
                    y_gene + EXON_HEIGHT / 2 + 0.01,
                    gene.name,
                    fontsize=9,
                    ha="center",
                    va="bottom",
                    color=GENE_LABEL_COLOR,
                )


def _gene_band(
    backend: PlotBackend,
    ax: Any,
    span: Tuple[int, int],
    y_gene: float,
    thickness: float,
    color: str,
    zorder: int,
) -> None:
    """Draw one horizontal band of a gene body at ``y_gene``."""
    x0, x1 = span
    backend.add_rectangle(
        ax,
        (x0, y_gene - thickness / 2),
        x1 - x0,
        thickness,
        facecolor=color,
        edgecolor=color,
        linewidth=0.5,
        zorder=zorder,
    )


def _draw_strand_arrows(
    backend: PlotBackend,
    ax: Any,
    strand: str,
    gene_start: int,
    gene_end: int,
    y_gene: float,
    region_width: int,
) -> None:
    """Draw strand direction arrows along a gene body."""
    tips, tri_height, tri_width, arrow_color = compute_arrow_geometry(
        gene_start, gene_end, region_width, strand
    )
    for tip_x in tips:
        base_x = tip_x - tri_width if strand == "+" else tip_x + tri_width
        backend.add_polygon(
            ax,
            [
                [tip_x, y_gene],
                [base_x, y_gene + tri_height],
                [base_x, y_gene - tri_height],
            ],
            facecolor=arrow_color,
            edgecolor=arrow_color,
            linewidth=0.5,
            zorder=5,
        )
