"""The regional LD heatmap panel, drawn under an association panel."""

from dataclasses import dataclass
from typing import Any, List, Optional

import numpy as np
import pandas as pd

from .._ld_matrix import prepare_ld_matrix
from ..backends.base import PlotBackend
from ..backends.composition import draw_ld_heatmap
from ..colors import LEAD_SNP_HIGHLIGHT_COLOR
from ..config import RegionConfig
from ..exceptions import ValidationError
from ..schemas import Canonical
from .association import AssociationInput


@dataclass(frozen=True)
class HeatmapPanel:
    """Prepared regional LD heatmap panel."""

    matrix: np.ndarray
    region: RegionConfig
    height: float
    x_positions: List[int]
    snp_ids: List[str]
    metric: str
    lead_snp_id: Optional[str]

    @classmethod
    def from_matrix(
        cls,
        ld_matrix: pd.DataFrame,
        snp_ids: List[str],
        *,
        source: AssociationInput,
        region: RegionConfig,
        height: float,
        metric: str,
    ) -> "HeatmapPanel":
        """Map heatmap SNP ids to positions through the selected association frame.

        Raises:
            ValidationError: If the source frame has no SNP id column, a
                requested SNP has multiple positions, or no heatmap SNP
                falls inside the region.
        """
        matrix, snp_ids = prepare_ld_matrix(ld_matrix, snp_ids)
        df = source.data
        rs_col, pos_col = source.rs_col, Canonical.POS
        if rs_col is None:
            raise ValidationError(
                "Cannot map heatmap to genomic coords: column "
                f"'{Canonical.RS}' not in GWAS data"
            )

        requested = df.loc[df[rs_col].isin(snp_ids)]
        position_counts = requested.groupby(rs_col, sort=False, observed=True)[
            pos_col
        ].nunique()
        ambiguous = position_counts[position_counts > 1]
        if not ambiguous.empty:
            raise ValidationError(
                "Regional heatmap SNP ID has multiple genomic positions: "
                f"{ambiguous.index[0]!r}"
            )
        snp_to_pos = dict(zip(requested[rs_col], requested[pos_col]))
        kept = [
            (i, snp_id, int(snp_to_pos[snp_id]))
            for i, snp_id in enumerate(snp_ids)
            if snp_id in snp_to_pos and region.start <= snp_to_pos[snp_id] <= region.end
        ]
        if not kept:
            raise ValidationError(
                "No SNPs from LD heatmap overlap with region - heatmap not rendered"
            )
        kept.sort(key=lambda record: record[2])
        indices, kept_ids, x_positions = (list(column) for column in zip(*kept))
        if len(set(x_positions)) != len(x_positions):
            raise ValidationError(
                "Regional heatmap SNPs must have distinct genomic positions"
            )

        return cls(
            matrix=matrix[np.ix_(indices, indices)],
            region=region,
            height=height,
            x_positions=x_positions,
            snp_ids=kept_ids,
            metric=metric,
            lead_snp_id=source.lead_snp_id,
        )

    def draw(self, backend: PlotBackend, ax: Any) -> None:
        """Draw the lower-triangle LD heatmap and its lead-SNP crosshair."""
        draw_ld_heatmap(
            backend,
            ax,
            self.matrix,
            self.x_positions,
            metric=self.metric,
            show_colorbar=True,
            outlines=(
                [(self.snp_ids.index(self.lead_snp_id), LEAD_SNP_HIGHLIGHT_COLOR)]
                if self.lead_snp_id in self.snp_ids
                else []
            ),
        )
        backend.set_xlim(ax, self.region.start, self.region.end)
        backend.hide_yaxis(ax)
