# pyLocusZoom User Guide

[![PyPI version](https://img.shields.io/pypi/v/pylocuszoom.svg)](https://pypi.org/project/pylocuszoom/)

Comprehensive documentation for pyLocusZoom - regional association plots for GWAS results with LD coloring, gene tracks, and recombination rate overlays.

## Table of Contents

- [Installation](#installation)
- [Quick Start](#quick-start)
- [Plot Types](#plot-types)
  - [Regional Association Plot](#regional-association-plot)
  - [Stacked Plots](#stacked-plots)
  - [eQTL Overlay](#eqtl-overlay)
  - [Fine-mapping Visualization](#fine-mapping-visualization)
  - [LD Heatmaps](#ld-heatmaps)
  - [Colocalization Plots](#colocalization-plots)
  - [PheWAS Plots](#phewas-plots)
  - [Forest Plots](#forest-plots)
  - [Miami Plots](#miami-plots)
  - [Manhattan Plots](#manhattan-plots)
  - [QQ Plots](#qq-plots)
  - [Stacked Manhattan Plots](#stacked-manhattan-plots)
  - [Manhattan and QQ Side-by-Side](#manhattan-and-qq-side-by-side)
  - [Suggestive line, footer and inflation factor](#suggestive-line-footer-and-inflation-factor)
- [Backends](#backends)
  - [Matplotlib (Static)](#matplotlib-static)
  - [Plotly (Interactive)](#plotly-interactive)
  - [Bokeh (Dashboard)](#bokeh-dashboard)
  - [Custom Backends](#custom-backends)
- [Plotter Reference](#plotter-reference)
  - [LocusZoomPlotter](#locuszoomplotter)
  - [plot() Method](#plot-method)
  - [plot_stacked() Method](#plot_stacked-method)
- [File Loaders](#file-loaders)
  - [GWAS Loaders](#gwas-loaders)
  - [eQTL Loaders](#eqtl-loaders)
  - [Fine-mapping Loaders](#fine-mapping-loaders)
  - [Gene Annotation Loaders](#gene-annotation-loaders)
- [Data Formats](#data-formats)
- [Species Support](#species-support)
- [Recipes & Examples](#recipes--examples)
- [API Stability](#api-stability)

---

## Installation

### pip (PyPI)

```bash
pip install pylocuszoom
```

### uv

```bash
uv add pylocuszoom
```

### conda (Bioconda)

```bash
conda install -c bioconda pylocuszoom
```

### Optional Dependencies

```bash
# For PySpark DataFrame support
pip install pylocuszoom[spark]
```

### External Requirements

**PLINK 1.9** is required for LD calculations. Install from [cog-genomics.org/plink](https://www.cog-genomics.org/plink/) and ensure it's on your PATH, or specify the path via `plink_path` parameter.

---

## Quick Start

```python
import pandas as pd
from pylocuszoom import LDConfig, LocusZoomPlotter

# Sample GWAS data
gwas_df = pd.DataFrame({
    "chr": [1] * 5,
    "pos": [1000000, 1000500, 1001000, 1001500, 1002000],
    "p_value": [0.05, 1e-4, 1e-8, 1e-6, 0.01],
    "rs": ["rs1", "rs2", "rs3", "rs4", "rs5"],
})

# Create plotter
plotter = LocusZoomPlotter(species="canine")

# The region is passed directly; every other option lives on a config model
fig = plotter.plot(
    gwas_df,
    chrom=1,
    start=999000,
    end=1003000,
    ld=LDConfig(lead_pos=1001000),  # Highlight the most significant SNP
)

# Save
fig.savefig("my_plot.png", dpi=150, bbox_inches="tight")
```

---

## Plot Types

### Regional Association Plot

The basic single-panel plot showing association signals with LD coloring.

![Regional association plot](../examples/matplotlib/regional_plot.png)

```python
from pylocuszoom import DisplayConfig, LDConfig, PanelInputs

fig = plotter.plot(
    gwas_df,
    chrom=1,
    start=1000000,
    end=2000000,
    ld=LDConfig(
        lead_pos=1500000,           # Lead SNP position
        ld_reference_file="geno",   # PLINK fileset for LD calculation
    ),
    display=DisplayConfig(
        show_recombination=True,    # Recombination rate overlay
        snp_labels=True,            # Label top SNPs (matplotlib only)
        label_top_n=5,              # How many to label
    ),
    panels=PanelInputs(
        genes_df=genes_df,          # Gene annotations
        exons_df=exons_df,          # Exon structure (optional)
    ),
)
```

**Features:**

- SNPs coloured by R² with the lead variant in five bins: blue below 0.2, then
  cyan, green, orange, and red from 0.8; grey where R² is unknown
- Lead SNP shown as purple diamond
- Gene track with intron/exon structure
- Recombination rate overlay (blue line, right y-axis)
- Genome-wide significance line (red dashed, default 5e-8)
- Top SNPs labelled with their ids from the `rs_col` column (matplotlib only)

### Stacked Plots

Compare multiple GWAS results vertically with a shared x-axis.

![Stacked plot](../examples/matplotlib/stacked_plot.png)

```python
fig = plotter.plot_stacked(
    [gwas_height, gwas_bmi, gwas_whr],
    chrom=1,
    start=1000000,
    end=2000000,
    lead_positions=[1500000, 1480000, 1520000],  # Per-panel leads
    panel_labels=["Height", "BMI", "WHR"],
    panels=PanelInputs(genes_df=genes_df),
)
```

**Features:**

- Vertical stacking with aligned x-axes
- Independent LD coloring per panel
- Shared gene track at bottom
- Optional recombination overlay (top panel only)

### eQTL Overlay

Add expression QTL data as a separate panel below GWAS results.

![eQTL overlay](../examples/matplotlib/eqtl_overlay.png)

```python
from pylocuszoom import EqtlInput, PanelInputs

eqtl_df = pd.DataFrame(
    {
        "chr": [1] * 3,
        "pos": [1000500, 1001200, 1002000],
        "p_value": [1e-6, 1e-4, 0.01],
        "gene": ["BRCA1", "BRCA1", "BRCA1"],
        "effect_size": [0.5, -0.3, 0.1],  # Optional: colors by effect direction
    }
)

fig = plotter.plot_stacked(
    [gwas_df],
    chrom=1,
    start=1000000,
    end=2000000,
    panels=PanelInputs(genes_df=genes_df, eqtl=EqtlInput(data=eqtl_df, gene="BRCA1")),
)
```

**Features:**

- Separate panel for eQTL associations
- Color by effect direction and size (warm up-triangles = positive, cool
  down-triangles = negative)
- Filter to specific target gene

### Fine-mapping Visualization

Visualize SuSiE or other fine-mapping results with credible set coloring.

![Fine-mapping plot](../examples/matplotlib/finemapping_plot.png)

```python
from pylocuszoom import FinemappingInput, PanelInputs

finemapping_df = pd.DataFrame(
    {
        "chr": [1] * 4,
        "pos": [1000500, 1001200, 1002000, 1003500],
        "pip": [0.85, 0.12, 0.02, 0.45],  # Posterior inclusion probability
        "cs": [1, 1, 0, 2],  # Credible set (0 = not in CS)
    }
)

fig = plotter.plot_stacked(
    [gwas_df],
    chrom=1,
    start=1000000,
    end=2000000,
    panels=PanelInputs(
        genes_df=genes_df,
        finemapping=FinemappingInput(data=finemapping_df, cs_col="cs"),
    ),
)
```

**Features:**

- PIP values shown as line plot
- Credible sets colored distinctly (CS1 = orange, CS2 = blue, CS3 = green, etc.)
- Variants not in credible sets shown in gray

### LD Heatmaps

Create triangular LD heatmaps showing pairwise linkage disequilibrium patterns.

For both standalone and regional heatmaps, supply unique, nonempty `snp_ids`
in matrix row order. If the DataFrame names its rows and columns, pyLocusZoom
aligns the columns to the rows and checks the IDs against that order. With
only one named axis, explicit IDs must match it and the other axis keeps
its order. For an unlabelled matrix the supplied IDs define the order.
When `snp_ids` is omitted, the standalone plot uses the row index and aligns
columns with matching labels, including permuted row numbers. Conflicting
labels raise `ValidationError` before any cells are drawn. Sets and mappings
cannot specify SNP order. For a positional matrix, only the caller can verify
that the supplied sequence matches the data.

To change the tick labels on a standalone heatmap, pass
`display_names={"rs1": "A", "rs2": "B"}` for a matrix containing rs1 and rs2.
Supply one unique, nonempty name per SNP. The plotter compares IDs as strings
and applies the names after aligning the data. Keep both original axes and
use the original SNP IDs for `lead_snp` and `highlight_snps`.

![LD heatmap](../examples/matplotlib/ld_heatmap.png)

```python
from pylocuszoom import LDHeatmapPlotter

# ld_matrix is a square DataFrame with SNP IDs as index/columns
# snp_ids is a list of SNP IDs in matrix order

ld_plotter = LDHeatmapPlotter()
fig = ld_plotter.plot_ld_heatmap(
    ld_matrix,
    snp_ids=snp_ids,
    lead_snp="rs12345",    # Highlight lead SNP (red)
    highlight_snps=None,   # Optional extra SNPs to mark (blue)
    metric="r2",           # or "dprime"
)
fig.savefig("ld_heatmap.png", dpi=150)
```

**Features:**

- Triangular heatmap showing pairwise LD (R² or D')
- White for zero LD, red for the highest LD and grey for missing values. The unused upper triangle stays blank.
- Optional lead SNP highlighting
- Colorbar legend with metric label

#### Integrated LD Heatmap with Regional Plot

Add an LD heatmap panel below a regional association plot:

![Regional plot with LD heatmap](../examples/matplotlib/regional_with_ld_heatmap.png)

```python
from pylocuszoom import LDConfig, LDHeatmapInput, LocusZoomPlotter, PanelInputs

plotter = LocusZoomPlotter(species="canine")

fig = plotter.plot(
    gwas_df,
    chrom=1,
    start=1000000,
    end=2000000,
    ld=LDConfig(lead_pos=1500000),
    panels=PanelInputs(
        ld_heatmap=LDHeatmapInput(matrix=ld_matrix, snp_ids=snp_ids, height=0.25)
    ),
)
```

**Features:**

- The regional heatmap needs at least two overlapping SNPs. One match emits a warning and omits the panel. Zero matches raise `ValidationError`.
- SNPs aligned with x-axis coordinates from GWAS data
- Works with both `plot()` and `plot_stacked()`
- Heatmap at very bottom in stacked plots

### Colocalization Plots

Visualize GWAS-eQTL colocalization by comparing association signals in a scatter plot with LD coloring.

Each shared coordinate must occur once in each input. The plot matches
normalized chromosome and position when both frames supply a chromosome,
or position alone for a single chromosome. Filter repeated measurements or
multiple variants at a shared coordinate before plotting. Otherwise
`plot_coloc` raises `ValidationError` to avoid counting combinations as
independent observations. A named lead must identify one matched row.
`calculate_colocalization_overlap` still returns all significant coordinate matches.

![Colocalization plot](../examples/matplotlib/colocalization_plot.png)

```python
from pylocuszoom import ColocConfig, ColocPlotter
import pandas as pd

# GWAS data with position and p-value
gwas_df = pd.DataFrame({
    "pos": [1000000, 1000500, 1001000, 1001500, 1002000],
    "p": [1e-8, 1e-6, 1e-4, 0.01, 0.05],
    "ld_r2": [1.0, 0.8, 0.5, 0.2, 0.1],  # Optional: LD with lead SNP
})

# eQTL data with position and p-value
eqtl_df = pd.DataFrame({
    "pos": [1000000, 1000500, 1001000, 1001500, 1002000],
    "p": [1e-6, 1e-8, 1e-5, 0.02, 0.1],
})

plotter = ColocPlotter()
fig = plotter.plot_coloc(
    gwas_df,
    eqtl_df,
    # ld_col is optional: it colours the points by LD
    config=ColocConfig(pos_col="pos", gwas_p_col="p", eqtl_p_col="p", ld_col="ld_r2"),
)
fig.savefig("colocalization.png", dpi=150)
```

**Features:**

- Scatter plot comparing GWAS -log10(p) vs eQTL -log10(p)
- Points colored by LD (R²) with the lead SNP, in the regional plot's five bins
- Lead SNP labeled on plot
- Pearson correlation coefficient and p-value displayed
- Significance threshold reference lines

**Effect Direction Coloring:**

Color points by whether GWAS and eQTL effects are in the same direction (congruent) or opposite (incongruent). This helps identify whether increased gene expression is associated with increased or decreased disease risk.

![Colocalization effect plot](../examples/matplotlib/colocalization_effect_plot.png)

```python
# Effect direction coloring requires effect size columns in both datasets
gwas_df = pd.DataFrame({
    "pos": [1000000, 1000500, 1001000],
    "p": [1e-8, 1e-6, 1e-4],
    "beta": [0.5, 0.3, -0.2],  # GWAS effect sizes
})

eqtl_df = pd.DataFrame({
    "pos": [1000000, 1000500, 1001000],
    "p": [1e-6, 1e-8, 1e-5],
    "slope": [0.8, 0.5, -0.4],  # eQTL effect sizes
})

fig = plotter.plot_coloc(
    gwas_df,
    eqtl_df,
    config=ColocConfig(
        pos_col="pos",
        gwas_p_col="p",
        eqtl_p_col="p",
        gwas_effect_col="beta",
        eqtl_effect_col="slope",
        color_by_effect=True,  # Green=same direction, Red=opposite
        h4_posterior=0.85,  # Display coloc H4 posterior probability
    ),
)
```

**Additional options:**

```python
fig = plotter.plot_coloc(
    gwas_df,
    eqtl_df,
    config=ColocConfig(pos_col="pos", gwas_p_col="p", eqtl_p_col="p", ld_col="ld_r2"),
    # Significance thresholds, per call; None draws no line
    gwas_threshold=5e-8,
    eqtl_threshold=1e-5,
)
```

**Interactive Plotly backend:**

```python
from pylocuszoom import ColocConfig, ColocPlotter

plotter = ColocPlotter(backend="plotly")
fig = plotter.plot_coloc(
    gwas_df,
    eqtl_df,
    config=ColocConfig(pos_col="pos", gwas_p_col="p", eqtl_p_col="p", ld_col="ld_r2"),
)

# Save as interactive HTML
fig.write_html("colocalization_interactive.html")

# Display in Jupyter notebook
from IPython.display import display, HTML
display(HTML(fig.to_html(include_plotlyjs='cdn')))
```

### PheWAS Plots

Visualize associations of a single variant across multiple phenotypes in a phenome-wide association study.

![PheWAS plot](../examples/matplotlib/phewas_plot.png)

```python
from pylocuszoom import StatsPlotter

phewas_df = pd.DataFrame({
    "phenotype": ["Height", "BMI", "T2D", "CAD", "HDL"],
    "p_value": [1e-15, 0.05, 1e-8, 1e-3, 1e-10],
    "category": ["Anthropometric", "Anthropometric", "Metabolic", "Cardiovascular", "Lipids"],
})

plotter = StatsPlotter()
fig = plotter.plot_phewas(
    phewas_df,
    variant_id="rs12345",
    category_col="category",
    significance_threshold=5e-8,
)
```

**Features:**

- Phenotypes grouped and colored by category
- Genome-wide significance line (red dashed)
- Optional effect direction markers
- 12-color palette for distinct categories

Pass `effect_col="beta"` for signed coefficients or `effect_col="OR"` for
odds ratios. Triangles point down below the reference value and up at or
above it. A missing effect gets a circle. The reference defaults to 1 for
a column named `OR` (case-insensitive) and 0 for other names. Set
`effect_null` explicitly for other scales or column names, for example
`effect_col="odds_ratio", effect_null=1.0`.

### Forest Plots

Create forest plots for meta-analysis visualization showing effect sizes with confidence intervals.

![Forest plot](../examples/matplotlib/forest_plot.png)

```python
from pylocuszoom import StatsPlotter

forest_df = pd.DataFrame({
    "study": ["Study A", "Study B", "Study C", "Meta-analysis"],
    "effect": [0.45, 0.52, 0.38, 0.46],
    "ci_lower": [0.30, 0.35, 0.20, 0.40],
    "ci_upper": [0.60, 0.69, 0.56, 0.52],
    "weight": [25, 35, 20, 100],  # Optional: affects marker size
})

plotter = StatsPlotter()
fig = plotter.plot_forest(
    forest_df,
    variant_id="rs12345",
    weight_col="weight",
    null_value=0.0,  # Reference line (0 for beta, 1 for OR)
    effect_label="Effect Size",
)
```

**Features:**

- Effect sizes as squares with confidence interval whiskers
- Marker size scaled by study weight (optional)
- Null effect reference line
- Study names as y-axis labels

### Miami Plots

Miami plots (mirrored Manhattan plots) compare two GWAS datasets side-by-side with a shared x-axis. The top panel shows -log10(p) ascending, while the bottom panel is inverted.

![Miami plot](../examples/matplotlib/miami_plot.png)

```python
import pandas as pd

from pylocuszoom import MiamiPlotter

# Two GWAS datasets to compare
gwas1 = pd.read_csv("gwas_study1.csv")
gwas2 = pd.read_csv("gwas_study2.csv")

plotter = MiamiPlotter()
fig = plotter.plot_miami(
    top_df=gwas1,
    bottom_df=gwas2,
    top_label="Study 1",
    bottom_label="Study 2",
    figsize=(14, 8),
)
fig.savefig("miami.png", dpi=150)
```

**Features:**

- Mirrored panels with shared x-axis and consistent chromosome colors
- Per-panel significance thresholds (`top_threshold`, `bottom_threshold`), each
  with its own [threshold key](#threshold-key)
- Panel labels to identify datasets
- SNP annotations independent per panel (`top_snp_annotations`, `bottom_snp_annotations`)
- Region highlighting across both panels (`highlight_regions`). Each entry is
  `(chrom, start, end)` in 1-based positions with `1 <= start <= end`, or
  `plot_miami` raises `ValidationError`; `1`, `"1"` and `"chr1"` name the same
  chromosome. The x axis sizes each chromosome by its largest plotted position,
  so a band stops there, and a region on a chromosome with no data, or starting
  past its last plotted position, is skipped with a `UserWarning`
- Plotly hover shows each point's raw axis values (cumulative genome position and
  −log10 p), not its chromosome, position or SNP ID; the bokeh figure has no hover
- Full support for all three backends (matplotlib, plotly, bokeh)

**Customization options:**

```python
fig = plotter.plot_miami(
    top_df=gwas1,
    bottom_df=gwas2,
    # Per-panel thresholds
    top_threshold=5e-8,
    bottom_threshold=1e-5,
    # Panel labels
    top_label="Discovery Cohort",
    bottom_label="Replication Cohort",
    # SNP annotations (list of SNP IDs; requires rs_col to be set)
    rs_col="rs",
    top_snp_annotations=["rs123"],
    bottom_snp_annotations=["rs456"],
    # Highlight regions (list of (chrom, start, end) tuples)
    highlight_regions=[(1, 1000000, 2000000), (5, 50000000, 51000000)],
)
```

**Interactive Plotly backend:**

```python
from pylocuszoom import MiamiPlotter

# Create plotter with Plotly backend
plotter = MiamiPlotter(species="human", backend="plotly")

fig = plotter.plot_miami(
    top_df=discovery_df,
    bottom_df=replication_df,
    top_label="Discovery",
    bottom_label="Replication",
    top_threshold=5e-8,
    bottom_threshold=5e-8,
    highlight_regions=[("6", 25_000_000, 35_000_000)],  # MHC region
    title="Discovery vs Replication GWAS",
)

# Save as interactive HTML
fig.write_html("miami_interactive.html")

# Display in Jupyter notebook
from IPython.display import display, HTML
display(HTML(fig.to_html(include_plotlyjs='cdn')))
```

**Interactive Bokeh backend:**

```python
from pylocuszoom import MiamiPlotter
from bokeh.io import output_file, save
from bokeh.resources import CDN
from bokeh.embed import file_html

# Create plotter with Bokeh backend
plotter = MiamiPlotter(species="human", backend="bokeh")

fig = plotter.plot_miami(
    top_df=discovery_df,
    bottom_df=replication_df,
    top_label="Discovery",
    bottom_label="Replication",
    top_threshold=5e-8,
    bottom_threshold=5e-8,
    highlight_regions=[("6", 25_000_000, 35_000_000)],
    title="Discovery vs Replication GWAS",
)

# Save as interactive HTML
output_file("miami_bokeh.html")
save(fig)

# Display in Jupyter notebook
from IPython.display import display, HTML
display(HTML(file_html(fig, CDN, "Miami Plot")))
```

### Manhattan Plots

Genome-wide Manhattan plots showing associations across all chromosomes.

![Manhattan plot](../examples/matplotlib/manhattan_plot.png)

```python
from pylocuszoom import ManhattanPlotter

plotter = ManhattanPlotter()
fig = plotter.plot_manhattan(
    gwas_df,
    significance_threshold=5e-8,
    figsize=(12, 5),
)
fig.savefig("manhattan.png", dpi=150)
```

**Features:**

- Chromosomes colored alternately for distinction
- Genome-wide significance threshold line (red dashed)
- A key to the threshold lines, such as `P = 5e-08` (see [Threshold key](#threshold-key))
- Automatic cumulative position calculation
- Chromosome labels on x-axis
- Optional [suggestive line and footer](#suggestive-line-footer-and-inflation-factor)

**Categorical Manhattan plots** (PheWAS-style) put a category on the x axis
instead of genomic position:

```python
from pylocuszoom import GenomeWideConfig, ManhattanPlotter

phewas_df = pd.DataFrame({
    "phenotype": ["Height", "BMI", "T2D", "CAD", "HDL"],
    "pvalue": [1e-15, 0.05, 1e-8, 1e-3, 1e-10],
    "phenotype_category": ["Anthropometric", "Anthropometric", "Metabolic", "Cardiovascular", "Lipids"],
})

fig = ManhattanPlotter().plot_manhattan(
    phewas_df,
    category_col="phenotype_category",
    config=GenomeWideConfig(p_col="pvalue"),
)
```

### QQ Plots

Quantile-quantile plots for assessing p-value distribution and detecting systematic bias.

![QQ plot](../examples/matplotlib/qq_plot.png)

```python
from pylocuszoom import ManhattanPlotter

plotter = ManhattanPlotter()
fig = plotter.plot_qq(
    gwas_df,
    show_confidence_band=True,
    show_lambda=True,
    figsize=(6, 6),
)
fig.savefig("qq_plot.png", dpi=150)
```

**Features:**

- Expected vs observed -log10(p) values
- 95% confidence band (beta distribution)
- Genomic inflation factor (λ) in title
- Identity line for reference

#### QQ from a sampled frame

A scan of tens of millions of tests is often too large to plot, so the caller
keeps every p-value below a cutoff and a random fraction of the rest. Plotted
as is, the QQ treats the sample as the whole scan: the kept tail is expected
far too low and the curve bends where the sampling starts. Name a weight
column in `GenomeWideConfig(weight_col=...)` holding each row's inverse
inclusion probability, 1 for a row kept outright and `1 / f` for a row kept
at random with probability `f`:

```python
import numpy as np

from pylocuszoom import GenomeWideConfig, ManhattanPlotter

cutoff, fraction = 1e-4, 0.01
rng = np.random.default_rng(0)
tail = full_df["p_value"] < cutoff
sampled = ~tail & (rng.uniform(size=len(full_df)) < fraction)
sample = full_df[tail | sampled].copy()
sample["weight"] = np.where(sample["p_value"] < cutoff, 1.0, 1 / fraction)

fig = ManhattanPlotter(species="canine").plot_manhattan_qq(
    sample, config=GenomeWideConfig(weight_col="weight")
)
```

A row's expected rank is then the cumulative weight up to it in p order, out
of the total weight, so a kept row lands at its rank in the full scan. The
confidence band and λ (a weighted median) use the same weights. Unit weights
give exactly the unweighted plot. `plot_qq`, `plot_manhattan_qq` and
`plot_manhattan_qq_stacked` read the weights; Manhattan and Miami panels
draw each row once. `plot_manhattan`, `plot_manhattan_stacked` and
`plot_miami` still check the column, so one config can serve every method: a
missing column or a weight that is not a positive, finite number raises
`ValidationError` in all six. A categorical `plot_manhattan` reads only
`p_col`.

### Stacked Manhattan Plots

Compare multiple GWAS studies in vertically stacked Manhattan plots with shared chromosome axis.

![Stacked Manhattan plot](../examples/matplotlib/manhattan_stacked.png)

```python
from pylocuszoom import ManhattanPlotter

plotter = ManhattanPlotter()
fig = plotter.plot_manhattan_stacked(
    [gwas_study1, gwas_study2, gwas_study3],
    panel_labels=["Study 1", "Study 2", "Study 3"],
    significance_threshold=5e-8,
    figsize=(12, 8),
    title="Multi-study GWAS Comparison",
)
fig.savefig("manhattan_stacked.png", dpi=150)
```

**Features:**

- Vertically stacked panels with aligned x-axes
- Shared chromosome coloring across panels
- Independent y-axes per panel
- Panel labels for study identification
- Optional overall figure title
- Optional [suggestive line and footer](#suggestive-line-footer-and-inflation-factor)

### Manhattan and QQ Side-by-Side

Combined Manhattan and QQ plots in a single figure for comprehensive GWAS summary.

![Manhattan and QQ side-by-side](../examples/matplotlib/manhattan_qq_sidebyside.png)

```python
from pylocuszoom import ManhattanPlotter

plotter = ManhattanPlotter()
fig = plotter.plot_manhattan_qq(
    gwas_df,
    significance_threshold=5e-8,
    show_confidence_band=True,
    show_lambda=True,
    figsize=(14, 5),
    title="GWAS Results",
)
fig.savefig("manhattan_qq.png", dpi=150)
```

**Features:**

- Manhattan plot on left (wider), QQ plot on right
- Shared significance threshold line on Manhattan
- Confidence band and λ on QQ plot
- Optional overall figure title
- Optional [suggestive line, footer and your own λ](#suggestive-line-footer-and-inflation-factor)

### Stacked Manhattan and QQ

`plot_manhattan_qq_stacked` draws one Manhattan and QQ row per GWAS, to compare
cohorts or phenotypes.

![Stacked Manhattan and QQ plots for three cohorts](../examples/matplotlib/manhattan_qq_stacked.png)

```python
fig = plotter.plot_manhattan_qq_stacked(
    [discovery_df, replication_df, meta_df],
    panel_labels=["Discovery", "Replication", "Meta-analysis"],
    significance_threshold=5e-8,
    figsize=(16, 12),
    title="Multi-cohort GWAS Summary",
)
fig.savefig("manhattan_qq_stacked.png", dpi=150)
```

Both stacked methods write each `panel_labels` entry in the top-left corner of
its Manhattan panel at 10 pt. `GenomeWideStyle(panel_label_position="above")`
makes it the panel's title instead, sized by `panel_title_fontsize` (10 pt when
unset), and widens the gap between rows until no title meets the tick labels of
the row above, chromosome labels rotated by `tick_rotation=90` included. The QQ
panels stay level with their Manhattan row. `plot_manhattan_stacked` then
writes its `title` above the figure instead of on the top panel.

```python
fig = plotter.plot_manhattan_qq_stacked(
    [discovery_df, replication_df, meta_df],
    panel_labels=["Discovery", "Replication", "Meta-analysis"],
    style=GenomeWideStyle(panel_label_position="above", panel_title_fontsize=14),
)
```

matplotlib measures the drawn titles and tick labels to size the gap, and
raises `ValidationError` for a figure too short to hold them. Bokeh reserves
room for each title itself. Plotly keeps its fixed row spacing: the
Manhattan-QQ grid leaves 8% of the figure height between rows, enough at
ordinary sizes, but the rows of a plotly `plot_manhattan_stacked` are 2% apart,
so a title there covers the bottom of the panel above. Keep plotly stacks at
`"inside"`.

### Suggestive line, footer and inflation factor

`plot_manhattan` (genomic and categorical), `plot_manhattan_stacked`,
`plot_manhattan_qq` and `plot_manhattan_qq_stacked` take these optional
arguments. Each defaults to `None`, which leaves the figure as it is.

| Argument | Methods | Effect |
|----------|---------|--------|
| `suggestive_threshold` | All four | P-value for a second, blue dashed line on every Manhattan panel, such as `1e-5`. |
| `footer` | All four | One small italic grey line under the panels, such as the sample size or model. |
| `lambda_gc` | `plot_manhattan_qq` | Inflation factor shown on the QQ panel instead of the one computed from the plotted p-values. |
| `lambda_gc` | `plot_manhattan_qq_stacked` | A sequence of inflation factors, one per DataFrame. A `None` or NaN entry computes that panel's value. A single number or a sequence of another length raises `ValidationError`. |

```python
fig = plotter.plot_manhattan_qq(
    gwas_df,
    significance_threshold=0.05 / len(gwas_df),
    suggestive_threshold=1e-5,
    lambda_gc=lambda_from_pipeline,
    footer="n = 2,345 dogs | GEMMA LMM",
)

fig = plotter.plot_manhattan_qq_stacked(
    [discovery_df, replication_df, meta_df],
    panel_labels=["Discovery", "Replication", "Meta-analysis"],
    suggestive_threshold=1e-5,
    lambda_gc=[1.02, 1.01, None],  # computes the meta-analysis value
    footer="GEMMA LMM, 10 principal components",
)
```

The panels move up until their x labels clear the footer. If a matplotlib
figure is too short for both, the call raises `ValidationError`. Pass a taller
`figsize`.

### Styling genome-wide plots

Every Manhattan, QQ, stacked, side-by-side and Miami method takes
`style=GenomeWideStyle(...)` for the chromosome palette, points, font sizes
and chromosome axis. Fields you leave unset keep the method's own look;
see [GenomeWideStyle](#genomewidestyle) for each field.

```python
import colorcet as cc
from pylocuszoom import GenomeWideStyle, ManhattanPlotter

style = GenomeWideStyle(
    palette=cc.glasbey_dark[::6],  # any list of colours; for a colormap, pass cmap.colors
    point_size=75,
    title_fontsize=30,
    panel_title_fontsize=26,
    axis_label_fontsize=20,
    tick_label_fontsize=18,
    tick_step=2,         # label chromosomes 1, 3, 5, ...
    tick_rotation=90,
)
fig = ManhattanPlotter(species="canine").plot_manhattan_qq(
    gwas_df, title="Coat colour", suggestive_threshold=1e-5, style=style
)
```

### Threshold key

Every Manhattan panel that draws a threshold line carries a key to it: a short
line in the line's colour, style and width, then the p-value as `P = 5e-08`.
This covers `plot_manhattan` (genomic and categorical), each panel of
`plot_manhattan_stacked`, the Manhattan panels of `plot_manhattan_qq` and
`plot_manhattan_qq_stacked`, and both halves of `plot_miami`. A panel with a
suggestive line has two entries side by side, the larger p-value first. A
panel that draws no line (`significance_threshold=None`) has no key, and a QQ
panel never has one.

The threshold lines are drawn over the points, so a dense panel does not hide
them.

The key is a frameless row in the right corner of the panel's headroom, the
space `y_headroom` leaves beyond the highest point: the top right of an
upright panel and the bottom right of the lower Miami panel. All three backends
draw it there. The key is on by default; turn it off with the style:

```python
from pylocuszoom import GenomeWideStyle, ManhattanPlotter

fig = ManhattanPlotter().plot_manhattan(
    gwas_df, style=GenomeWideStyle(show_threshold_legend=False)
)
```

The label uses the fewest digits that give the threshold back: `5e-8` reads
`P = 5e-08` and `2.5e-6` reads `P = 2.5e-06`. A threshold that needs more than
three significant figures, such as `0.05 / 3`, is shown to three
(`P = 1.67e-02`). If a short panel's highest peak sits at its right edge and
reaches the key, raise `y_headroom`.

---

## Backends

pyLocusZoom supports three rendering backends for different use cases.

| Backend | Output | Best For | SNP Labels |
|---------|--------|----------|------------|
| `matplotlib` | PNG, PDF, SVG | Publications, presentations | Yes (adjustText) |
| `plotly` | Interactive HTML | Web reports, exploration | No (hover instead) |
| `bokeh` | Interactive HTML | Dashboards, web apps | No (hover instead) |

**Interactive examples:** [examples/plotly/](../examples/plotly/) and
[examples/bokeh/](../examples/bokeh/) hold HTML exports of most plot types. GitHub
shows HTML files as source, so download a file (or clone the repository) and open it
in a browser. The files load plotly.js and BokehJS from a CDN, so they need network
access.

### Hover coverage

Only the regional family carries per-SNP tooltips. The other plot types show the
raw axis values in plotly and have no hover in bokeh.

| Plot | plotly hover | bokeh hover |
|------|--------------|-------------|
| Regional association panel (`plot`, `plot_stacked`, with or without an LD heatmap) | SNP, position, p-value, r² | SNP, position, p-value, r² |
| eQTL panel | position, p-value, effect, gene | position, p-value, effect, gene |
| Fine-mapping panel | position, PIP, credible set | position, PIP, credible set |
| Manhattan, stacked Manhattan, Manhattan + QQ, Miami | raw x (cumulative genome position) and y (−log10 p) | none |
| QQ | raw x (expected −log10 p) and y (observed −log10 p) | none |
| Colocalization | raw x (GWAS −log10 p) and y (eQTL −log10 p) | none |
| LD heatmap (standalone or regional panel) | plotly's default: matrix column and row index, r² | none |
| PheWAS, forest | raw x and y | none |

### Matplotlib (Static)

Default backend for publication-quality static plots.

```python
plotter = LocusZoomPlotter(species="canine", backend="matplotlib")
fig = plotter.plot(gwas_df, chrom=1, start=1e6, end=2e6)
fig.savefig("plot.png", dpi=300, bbox_inches="tight")
fig.savefig("plot.pdf")  # Vector format for publications
```

**Unique features:**

- SNP labels with automatic positioning (adjustText library)
- High DPI for print quality
- Vector formats (PDF, SVG) supported

### Plotly (Interactive)

Interactive plots for web reports and data exploration.

```python
plotter = LocusZoomPlotter(species="canine", backend="plotly")
fig = plotter.plot(gwas_df, chrom=1, start=1e6, end=2e6)
fig.write_html("plot.html")
fig.show()  # Opens in browser
```

`write_html` embeds the whole plotly.js bundle (about 4.9 MB) by default, so the
file opens offline. Pass `include_plotlyjs="cdn"` for a file of a few kilobytes
that loads plotly.js from `cdn.plot.ly` when opened.

**Unique features:**

- Hover tooltips on regional plots showing SNP ID, position, p-value, LD (see
  [Hover coverage](#hover-coverage) for the other plot types)
- Pan and zoom
- Export to PNG/SVG from browser

### Bokeh (Dashboard)

Interactive plots optimized for dashboard integration.

```python
from bokeh.io import output_file, save
from pylocuszoom import LocusZoomPlotter

plotter = LocusZoomPlotter(species="canine", backend="bokeh")
fig = plotter.plot(gwas_df, chrom=1, start=1e6, end=2e6)
output_file("plot.html")
save(fig)
```

**Unique features:**

- Hover tooltips on regional plots only (see [Hover coverage](#hover-coverage))
- Pan and zoom
- Easy integration with Bokeh server applications

### Custom Backends

A custom backend implements the `PlotBackend` protocol in
`pylocuszoom/backends/base.py`, which carries drawing primitives only: legends
and the recombination overlay are composed above it in
`backends/composition.py`. `SupportsSNPLabels` (matplotlib-style repositioned
labels) is the one optional capability, negotiated with a `@runtime_checkable`
protocol: a backend opts in by implementing `add_snp_labels` and out by
omitting it, and still renders every plot family without it.
[ARCHITECTURE.md](ARCHITECTURE.md) describes the seam.

---

## Plotter Reference

This guide is curated. It covers the plotter classes and the parameters most
people reach for, not every public name. For the complete public surface see
the Public API Surface table in [CODEMAP.md](CODEMAP.md).

### Specialized Plotter Classes

pyLocusZoom provides specialized plotter classes for different plot types:

| Class | Purpose |
|-------|---------|
| `LocusZoomPlotter` | Regional association plots with LD coloring |
| `ManhattanPlotter` | Genome-wide Manhattan and QQ plots |
| `MiamiPlotter` | Two-trait mirrored Manhattan plots |
| `StatsPlotter` | PheWAS and forest plots |
| `LDHeatmapPlotter` | Pairwise LD heatmaps |
| `ColocPlotter` | GWAS × eQTL colocalisation scatter |

```python
from pylocuszoom import LocusZoomPlotter, ManhattanPlotter, StatsPlotter

# Regional plots
regional = LocusZoomPlotter(species="canine")
fig = regional.plot(gwas_df, chrom=1, start=1e6, end=2e6)

# Manhattan/QQ plots
manhattan = ManhattanPlotter()
fig = manhattan.plot_manhattan(gwas_df)

# PheWAS/forest plots
stats = StatsPlotter()
fig = stats.plot_phewas(phewas_df, variant_id="rs12345")
```

### LocusZoomPlotter

The main class for creating regional association plots.

```python
plotter = LocusZoomPlotter(
    species="canine",           # "canine", "feline", "human", etc.
    genome_build="canfam3.1",   # Build for coordinate system (auto-selected)
    backend="matplotlib",       # "matplotlib", "plotly", "bokeh"
    plink_path=None,            # Path to PLINK (auto-detects)
    recomb_data_dir=None,       # Custom recombination maps
    genomewide_threshold=5e-8,  # Significance line threshold
    auto_genes=False,           # Auto-fetch gene track from Ensembl
)
```

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `species` | str | `"canine"` | Species name. `"canine"` has built-in recombination maps. |
| `genome_build` | str | Auto | Genome build (`"canfam3.1"`, `"canfam4"`, `"felCat9"`). |
| `backend` | str | `"matplotlib"` | Rendering backend. |
| `plink_path` | str | Auto | Path to PLINK executable. |
| `recomb_data_dir` | str | Auto | Directory with recombination maps. |
| `genomewide_threshold` | float | `5e-8` | P-value for significance line. |
| `auto_genes` | bool | `False` | If `True`, fetch the gene track with exon structure when `genes_df` is not supplied. |

### plot() Method

Create a single regional association plot. The region is passed directly;
every other option is a field of one of four frozen config models, so each is
declared once and a model built in a notebook can serve many calls.

```python
from pylocuszoom import ColumnConfig, DisplayConfig, LDConfig, PanelInputs

fig = plotter.plot(
    gwas_df,                    # Required: GWAS results
    chrom=1,                    # Required: chromosome
    start=1000000,              # Required: start position
    end=2000000,                # Required: end position
    columns=ColumnConfig(),     # Column names in gwas_df
    display=DisplayConfig(),    # Labels, overlay, gene fetching, figure size
    ld=LDConfig(),              # Lead SNP and LD source
    panels=PanelInputs(),       # Frames for the optional panels
    significance_threshold=5e-8,  # Omit to inherit the plotter; None for no line
)
```

#### Parameters

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `gwas_df` | DataFrame | Required | GWAS results with position and p-value columns. |
| `chrom` | int or str | Required | Chromosome. |
| `start` | int | Required | Region start position (bp, `>= 1`). |
| `end` | int | Required | Region end position (bp, `> start`). |
| `columns` | `ColumnConfig` | `ColumnConfig()` | Column names, below. |
| `display` | `DisplayConfig` | `DisplayConfig()` | Display options, below. |
| `ld` | `LDConfig` | `LDConfig()` | LD options, below. |
| `panels` | `PanelInputs` | `PanelInputs()` | Optional-panel frames, below. |
| `significance_threshold` | float or None | plotter's `genomewide_threshold` | P-value for the significance line; `None` draws none. |
| `liftover` | `LiftoverConfig` | `LiftoverConfig()` | Lift source-build sumstats to the plotter's build, below. |

> **Note:** all arguments after `gwas_df` are keyword-only.

#### ColumnConfig

| Field | Type | Default | Description |
|-------|------|---------|-------------|
| `chrom_col` | str or None | `"chr"` | Chromosome column name in gwas_df. A frame without it raises; `None` selects the region by position only, for a frame already scoped to the region's chromosome. |
| `pos_col` | str | `"pos"` | Position column name in gwas_df. |
| `p_col` | str | `"p_value"` | P-value column name in gwas_df. |
| `rs_col` | str | `"rs"` | SNP ID column name in gwas_df. |

#### GenomeWideConfig

The column contract for the genome-wide families (`plot_manhattan`, `plot_qq`,
their stacked and side-by-side variants, and `plot_miami`).

| Field | Type | Default | Description |
|-------|------|---------|-------------|
| `chrom_col` | str | `"chr"` | Chromosome column name. |
| `pos_col` | str | `"pos"` | Position column name. |
| `p_col` | str | `"p_value"` | P-value column name. |
| `custom_chrom_order` | list[str] | None | Chromosome order along the axis, overriding the plotter species. Each chromosome is listed once; a leading `chr` is ignored, so listing both `1` and `chr1` raises a `ValidationError`. The canine order places PLINK's numeric sex codes beside their letters (X, 39, XY, 41, Y, 40, MT, 42); the feline order runs A1 to F2, then X, Y, MT. |
| `weight_col` | str | None | Column holding the number of tests each row stands for, for a frame that samples a larger scan. QQ panels and their λ then describe the whole scan; Manhattan panels draw each row once. Every weight must be positive and finite; the genomic Manhattan, stacked and Miami methods check this too. See [QQ from a sampled frame](#qq-from-a-sampled-frame). |

#### GenomeWideStyle

Styling for the genome-wide families, passed as `style=`. `None` keeps the
value each method draws with by default, which differs by method: chromosome ticks
are 8 pt on a genomic axis and 10 pt on a category axis, categorical points
are larger, and stacked figures use smaller panel titles and axis labels.

| Field | Type | Default | Description |
|-------|------|---------|-------------|
| `palette` | sequence of colours | None | Colours cycled over the chromosomes in display order, or over the categories of a categorical Manhattan. Any matplotlib colour spec, stored as hex. For a matplotlib colormap, pass its `colors`. `None` keeps the default glasbey palette. |
| `point_size` | float | None | Marker area in matplotlib `s` units for Manhattan and QQ points. |
| `point_alpha` | float | None | Marker opacity in (0, 1]. `None` draws opaque points. |
| `title_fontsize` | int | 14 | The figure title that `title=` sets on Manhattan-QQ, stacked and Miami figures. |
| `panel_title_fontsize` | int | None | Each panel's title: the QQ λ title, the `title` of a single `plot_manhattan` or `plot_qq`, and stacked panel labels drawn `"above"`. |
| `axis_label_fontsize` | int | None | X and y axis labels. |
| `tick_label_fontsize` | int | None | Tick labels on both axes. |
| `tick_step` | int | 1 | Label every n-th chromosome or category that carries data, starting with the first. At least 1. |
| `tick_rotation` | int | None | Chromosome or category tick label rotation in degrees. |
| `chrom_gap` | int | 1,000,000 | Gap between chromosomes in base pairs. The gap and each cumulative position must be at most `2**53 - 1` so adjacent bases stay distinct on the axis. |
| `line_style` | str | `"--"` | Linestyle of the significance and suggestive lines and the QQ diagonal: `"-"`, `"--"`, `":"` or `"-."`. |
| `line_width` | float | 1.0 | Width of the same lines. |
| `title_fontweight` | str | `"bold"` | Weight of the figure title and panel titles: `"bold"` or `"normal"`. |
| `point_edge_width` | float | None | Outline width of Manhattan and QQ points; `0` draws no outline. `None` keeps 0.1 on Manhattan points and 0.02 on QQ points. |
| `y_headroom` | float | 0.1 | Space left above the highest Manhattan point or threshold line, as a fraction of its height. A Manhattan panel and the QQ panel beside it, and the two Miami halves, share one limit padded from the higher of the two. |
| `manhattan_qq_width_ratio` | float | 2.5 | Width of the Manhattan panel relative to the QQ panel in a Manhattan-QQ figure. |
| `show_threshold_legend` | bool | True | Whether each Manhattan panel carries a [key to its threshold lines](#threshold-key), one `P = 5e-08` entry per line drawn. |
| `panel_label_position` | str | `"inside"` | Where `plot_manhattan_stacked` and `plot_manhattan_qq_stacked` draw each `panel_labels` entry: `"inside"`, in the top-left corner of its Manhattan panel at 10 pt, or `"above"`, as the panel's title with room cleared between rows. See [Stacked Manhattan and QQ](#stacked-manhattan-and-qq). Miami labels stay inside. |

All three backends apply every field, though plotly keeps its fixed row
spacing under `panel_label_position="above"`. Corner panel labels and Miami SNP
annotations keep their own sizes.

#### DisplayConfig

| Field | Type | Default | Description |
|-------|------|---------|-------------|
| `snp_labels` | bool | True | Whether to label top SNPs (matplotlib only). |
| `label_top_n` | int | None | Number of top SNPs to label per panel. `None` takes the method default: 5 on `plot()`, 3 on `plot_stacked()`. |
| `show_recombination` | bool | True | Set to `False` to skip the overlay, including any supplied `recomb_df`. |
| `auto_genes` | bool | None | Fetch the gene track with exon structure when `genes_df` is not supplied; `None` inherits the constructor setting. |
| `figsize` | tuple | `(12, 8)` | Figure size (width, height) in inches. `plot_stacked()` uses the height as a floor and grows with the panel count. |

#### LDConfig

| Field | Type | Default | Description |
|-------|------|---------|-------------|
| `lead_pos` | int | None | Lead SNP position to highlight, inside the region (`start` to `end` inclusive). Auto-detected as the strongest in-region p-value when omitted. |
| `ld_reference_file` | str | None | PLINK fileset (without extension) for LD calculation. Requires a lead. |
| `ld_col` | str | None | Column name if LD is pre-computed in gwas_df. Mutually exclusive with `ld_reference_file`. |

#### LiftoverConfig

| Field | Type | Default | Description |
|-------|------|---------|-------------|
| `lifter` | `CoordinateLifter` | None | Object with pyliftover's `convert_coordinate`, such as `pyliftover.LiftOver`. |
| `chain_path` | str or path | None | UCSC chain from the sumstats build to the plotter's build. Mutually exclusive with `lifter`; loaded chains are cached per path. |
| `lift_recombination` | bool | False | Lift the recombination maps the plotter loads through the same chain instead of the registered one. The maps must be in the chain's source build. |

#### PanelInputs

| Field | Type | Default | Description |
|-------|------|---------|-------------|
| `genes_df` | DataFrame | None | Gene annotations for track. |
| `exons_df` | DataFrame | None | Exon annotations for gene structure; needs `chr`, `start`, `end` and `gene_name`. |
| `recomb_df` | DataFrame | None | Custom map with one `pos` column and one `rate` column. Use finite numeric positions and rates. A missing rate leaves a gap. Include the rows that bracket the region or supply the whole chromosome. |
| `eqtl` | `EqtlInput` | None | The eQTL panel: `data`, `gene` (exact match on a `gene` column), `threshold` in (0, 1] (default `1e-5`), and `chrom_col` (default `"chr"`, `None` for position only). |
| `finemapping` | `FinemappingInput` | None | The fine-mapping panel: `data` with `pos` and `pip`, `cs_col` (default `"cs"`, which may be absent; another name must exist; `None` for no credible sets), and `chrom_col`. |
| `ld_heatmap` | `LDHeatmapInput` | None | The LD heatmap panel: `matrix`, `snp_ids` (required; ids must match the GWAS SNP id column, and at least one must fall inside the region, or the call raises), `height` (> 0, default `0.25`) and `metric` (`"r2"` or `"dprime"`). |

Every frame, including the ones inside the three panel models, also accepts a
PySpark DataFrame.

All config models are frozen: build a new instance rather than changing one.
`plot()` and `plot_stacked()` combine them into one internal `PlotConfig` or
`StackedPlotConfig`, which holds the rules across models (a PLINK fileset needs
a lead, every lead lies inside the region), so an invalid combination raises
`ValidationError` before anything is drawn.

### plot_stacked() Method

Create stacked plots comparing multiple GWAS. It takes the same four config
models as `plot()`, plus one list per panel-specific value.

```python
fig = plotter.plot_stacked(
    gwas_dfs,                   # Required: list of GWAS DataFrames
    chrom=1,                    # Required: chromosome
    start=1000000,              # Required: start position
    end=2000000,                # Required: end position
    columns=ColumnConfig(),     # As on plot()
    display=DisplayConfig(),    # As on plot(); label_top_n defaults to 3
    ld=LDConfig(),              # lead_pos and ld_reference_file apply to every panel
    panels=PanelInputs(),       # As on plot()
    lead_positions=None,        # Per-panel lead SNP positions
    panel_labels=None,          # Labels for each panel
    ld_reference_files=None,    # Per-panel PLINK filesets
    significance_threshold=5e-8,  # As on plot()
    liftover=LiftoverConfig(),  # As on plot(), applied to every panel
)
```

#### Parameters

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `gwas_dfs` | list | Required | List of GWAS DataFrames. |
| `chrom` | int or str | Required | Chromosome. |
| `start` | int | Required | Region start position (bp). |
| `end` | int | Required | Region end position (bp). |
| `columns`, `display`, `ld`, `panels` | models | defaults | As on `plot()`. |
| `lead_positions` | list | None | Lead SNP positions, one per panel. Required with a broadcast `ld.ld_reference_file`. |
| `panel_labels` | list | None | Labels, one per panel. |
| `ld_reference_files` | list | None | PLINK filesets, one per panel, replacing the broadcast `ld.ld_reference_file`. |
| `significance_threshold` | float or None | plotter's `genomewide_threshold` | As on `plot()`. |
| `liftover` | `LiftoverConfig` | `LiftoverConfig()` | As on `plot()`, applied to every frame; the window spans the lifted SNPs of all panels. |

#### ColocConfig

The value `ColocPlotter.plot_coloc(gwas_df, eqtl_df, config=...)` takes. The
two thresholds and the title are per-call arguments of `plot_coloc`, not
fields.

| Field | Type | Default | Description |
|-------|------|---------|-------------|
| `chrom_col` | str or None | `"chr"` | Shared chromosome column. When both inputs carry it, variants match on chromosome and position, and neither may hold null chromosomes. When only one input carries the default column, it must hold a single chromosome and variants match on position. A custom column must be present in both inputs. Pass None for position-only matching. |
| `gwas_p_col` | str | `"p_gwas"` | GWAS p-value column. |
| `eqtl_p_col` | str | `"p_eqtl"` | eQTL p-value column. |
| `pos_col` | str | `"pos"` | Position column, shared by both frames. Each position must be a finite positive integer. Missing positions raise `ValidationError` before matching. |
| `rs_col` | str or None | `"rs"` | SNP id column; the default may be absent. |
| `ld_col` | str or None | None | Pre-computed LD column in `gwas_df`, which colours the points. |
| `lead_snp` | str or None | None | SNP id of the lead to highlight and label. |
| `show_correlation` | bool | True | Show the Pearson correlation. |
| `color_by_effect` | bool | False | Colour by effect-direction agreement; needs both effect columns. |
| `gwas_effect_col`, `eqtl_effect_col` | str or None | None | Effect-size columns. |
| `h4_posterior` | float or None | None | COLOC H4 posterior probability to display, in [0, 1]. |
| `figsize` | tuple | `(8, 8)` | Figure size in inches. |

### Parameter Naming Conventions

`LDConfig.lead_pos` and `ld_reference_file` are singular: on `plot()` they
describe the one panel, on `plot_stacked()` they apply to every panel.
`lead_positions` and `ld_reference_files` are the per-panel lists, one entry
per GWAS frame, and override the broadcast value.

---

## File Loaders

pyLocusZoom includes convenience functions for loading common file formats directly into DataFrames ready for plotting.
Header names must be unique. The loaders reject duplicate headers before
pandas can rename a second column, such as `BP`, to `BP.1`. An explicit
`BP.1` header alongside `BP` is valid.
Choose one source for each variant ID and coordinate. For example, a
PLINK file with both `BP` and `POS` has two competing position columns.
PLINK and SuSiE loaders reject conflicting aliases before transforming data.

### GWAS Loaders

| Function | Format | Description |
|----------|--------|-------------|
| `load_gwas()` | Auto | Auto-detects format from filename |
| `load_plink_assoc()` | PLINK 1.x and 2 | `.assoc`, `.assoc.linear`, `.assoc.logistic`, `.qassoc`, and PLINK 2 `--glm` output (`.glm.linear`, `.glm.logistic`), whose header line starts with `#CHROM`. Identifiers such as `0001` and `NA` stay intact. |
| `load_regenie()` | REGENIE | `.regenie` files |
| `load_bolt_lmm()` | BOLT-LMM | `.stats` files |
| `load_gemma()` | GEMMA | `.assoc.txt` files |
| `load_saige()` | SAIGE | Prefers `p.value` (SPA-adjusted for binary traits) over the unadjusted `p.value.NA`. |
| `load_gwas_catalog()` | GWAS Catalog | Summary statistics format |

```python
from pylocuszoom import load_gwas, load_plink_assoc, load_regenie

# Auto-detect format from filename extension
gwas_df = load_gwas("results.assoc.linear")

# Or use a specific loader; rename after loading if you want other names
gwas_df = load_plink_assoc("results.assoc").rename(columns={"pos": "position"})

# REGENIE (handles LOG10P conversion automatically)
gwas_df = load_regenie("ukb_chr1.regenie")
```

### eQTL Loaders

| Function | Format | Description |
|----------|--------|-------------|
| `load_gtex_eqtl()` | GTEx | Significant variant-gene pairs |
| `load_eqtl_catalogue()` | eQTL Catalogue | Standardized eQTL format |
| `load_matrixeqtl()` | MatrixEQTL | R MatrixEQTL output |

```python
from pylocuszoom import load_gtex_eqtl, load_eqtl_catalogue

# Load GTEx data, optionally filter to specific gene
eqtl_df = load_gtex_eqtl(
    "GTEx_Analysis_v8.signif_variant_gene_pairs.txt.gz",
    gene="BRCA1",  # Filter to BRCA1 associations
)

# eQTL Catalogue format
eqtl_df = load_eqtl_catalogue("eqtl_results.tsv", gene="TP53")
```

**Output columns:** `pos`, `p_value`, `gene`, `effect_size`, and `chr` when supplied.
GTEx variant IDs must provide a chromosome after any `chr` prefix and an
absolute position. A file carrying
only relative `tss_distance` is rejected because it does not locate a variant.
If the file also supplies `chr`, `pos` or `POS`, these coordinates must agree
with the variant ID before gene filtering. `CHR1` and `1` count as the same chromosome.
The GTEx `gene` filter searches all available identifiers by literal,
case-insensitive substring. The output keeps an existing `gene` column.
Otherwise the first available column in the order `gene_id`, `gene_name`,
`phenotype_id` becomes `gene`. Filtering by symbol can therefore return an
Ensembl ID in the `gene` column.

`calculate_colocalization_overlap(gwas_df, eqtl_df)` matches canonical chromosome
and absolute position, without allele harmonization. Custom names use
`gwas_chrom_col`, `eqtl_chrom_col` and the position/p-value arguments.
Both inputs and `p_threshold` (default `1e-5`) require p-values in (0, 1].
A pair qualifies when both p-values are strictly below `p_threshold`.
If both inputs are already scoped to one chromosome and omit `chr`, pass
`common_chrom=1` explicitly. Any supplied chromosome values must agree with it.
The result has `chr`, `pos`, `p_value_gwas` and `p_value_eqtl` columns. This helper
finds significant coordinate matches; it does not perform statistical colocalization.

### Fine-mapping Loaders

| Function | Format | Description |
|----------|--------|-------------|
| `load_susie()` | SuSiE | susieR output (TSV) |
| `load_finemap()` | FINEMAP | `.snp` output file |
| `load_caviar()` | CAVIAR | `.set` output file |
| `load_polyfun()` | PolyFun | PolyFun+SuSiE output |

```python
from pylocuszoom import FinemappingInput, PanelInputs, load_finemap, load_susie

# SuSiE results (handles credible set standardization)
susie_df = load_susie("susie_results.tsv")
# Output: pos, pip, cs (credible set, 0 = not in CS), rs; no chr column

# FINEMAP results (preserves PIPs and any supplied credible-set membership)
finemap_df = load_finemap("finemap_output.snp")

# SuSiE output has no chromosome column, so select its rows by position only
fig = plotter.plot_stacked(
    [gwas_df],
    chrom=1,
    start=1e6,
    end=2e6,
    panels=PanelInputs(
        finemapping=FinemappingInput(data=susie_df, chrom_col=None)
    ),
)
```

**Output columns:** `pip`, plus `pos` and `cs` where the source supplies them.
The fine-mapping panel selects rows by chromosome, and `load_susie` emits no
`chr` column: add one, or pass `FinemappingInput(..., chrom_col=None)` for a
frame that holds only the plotted chromosome.
FINEMAP and CAVIAR loaders do not infer credible sets from cumulative PIPs.
Supply membership from the inference method that produced your results, or plot
PIPs without set assignments. CAVIAR requires a SNP annotation merge to add
absolute positions before plotting. `cs_col` names a supplied credible-set
column in the output. Choose a name distinct from `chr`, `pos`, `rs`, `pip`
and any unrelated metadata.

### Gene Annotation Loaders

| Function | Format | Description |
|----------|--------|-------------|
| `load_gtf()` | GTF/GFF3 | Standard gene annotation format |
| `load_bed()` | BED | Converts zero-based, half-open BED4+ features to one-based inclusive coordinates. A BED interval of `[100, 200)` covers bases 101 through 200. Zero-length intervals are skipped. |
| `load_ensembl_genes()` | Ensembl | BioMart gene export |

BED and BioMart preserve literal names such as `NA` and `007`. BioMart also
preserves leading zeros in gene IDs.

```python
from pylocuszoom import PanelInputs, load_bed, load_gtf

# Load genes and exons from GTF
genes_df = load_gtf("gencode.v40.annotation.gtf.gz", feature_type="gene")
exons_df = load_gtf("gencode.v40.annotation.gtf.gz", feature_type="exon")

# Load from BED file
genes_df = load_bed("genes.bed")

# Use in plot
fig = plotter.plot(
    gwas_df, chrom=1, start=1e6, end=2e6,
    panels=PanelInputs(genes_df=genes_df, exons_df=exons_df),
)
```

**Output columns** include `chr`, `start`, `end`, `gene_name`, `strand` and
`gene_id` when the file provides that attribute.

---

## Data Formats

### GWAS Results DataFrame

| Column | Type | Required | Description |
|--------|------|----------|-------------|
| `chr` | str or int | Yes | Chromosome. Regional plots select the region's rows by it; pass `ColumnConfig(chrom_col=None)` for a frame that holds only the plotted chromosome. |
| `pos` | int | Yes | Genomic position (bp, 1-based). |
| `p_value` | float | Yes | P-value (0 < p ≤ 1). |
| `rs` | str | For LD/labels | SNP identifier. |

These are the canonical column names: every `load_*` function emits them and
every plotter defaults to them, so a loaded frame plots without renaming.
Other names, including GEMMA's own `ps` and `p_wald`, are named through
`ColumnConfig` and `GenomeWideConfig`.

Positions must be finite, positive whole numbers in a numeric column. For
example, `100.0` is valid and `100.75` is rejected. Regional plots check positions
before selecting the interval. Genome-wide plots first drop rows with invalid
p-values, then check positions on the remaining rows. A p-value with a nonzero
imaginary component is invalid even if its real part is in range.

If two input columns would share the same output name, the loader raises
`LoaderValidationError` with the source names and destination. For example,
choose one of `SNP` and `rs` before loading a PLINK file that contains both.

Regional plots select chromosome and inclusive position bounds before choosing a
lead, scaling axes, labeling points or calculating LD. A frame without the
`chrom_col` column raises; pass `ColumnConfig(chrom_col=None)` for a frame that
already holds only the requested chromosome. In stacks, shared `LDConfig`
values apply to every panel unless a per-panel list overrides them, and every
panel computing LD from a reference fileset needs a lead position. A lead
position shared by multiple variants selects the strongest p-value at that
position, with input order breaking ties. Lead selection uses the original
p-values even when extremely small values share the same plotted height.
That row also defines label eligibility. Nearby non-lead variants are excluded
before ranking labels. If a requested reference lead is missing from the
retained rows, the affected panel warns and skips PLINK. Precomputed LD
colours remain available without a lead. A reference lead that fails to lift
still raises an error.
For precomputed LD, provide R² values in `[0, 1]`; values up to `1e-6` outside
that range, such as single-precision round-off, are accepted. Missing values are grey.
When you request reference LD, the plot uses the computed values even if the
frame already has an `R2` column. The caller's frame is unchanged. Regional
heatmaps sort SNPs and both matrix axes together, and require distinct
retained genomic positions.
Each requested SNP identifier must map to at most one position in the region.

Every frame of a genome-wide stack is read through the same `GenomeWideConfig`
column names, and QQ compositions and Miami hover read those same columns. A
frame in other names, such as GEMMA's own `ps` and `p_wald`, raises until you
name them. Manhattan, stacked, Manhattan + QQ and Miami plots require a
non-missing chromosome and a numeric position of 1 or more on every row
they draw. A null, non-numeric, zero or negative position raises
`ValidationError`, so shift 0-based coordinates by one
first. Rows already dropped for an invalid p-value are not checked.
Unselected metadata never replaces a configured role. Requested colocalization LD columns
must exist in their declared source frame. Effect columns are required in their
declared sources only when `color_by_effect=True`.

Categorical Manhattan plots render missing categories as `Uncategorised`.
An explicit category order sets priority; other observed categories append in
alphabetical order so retained observations remain visible.

```python
gwas_df = pd.DataFrame({
    "chr": [1, 1, 1],
    "pos": [1000000, 1000500, 1001000],
    "p_value": [1e-8, 1e-6, 0.05],
    "rs": ["rs123", "rs456", "rs789"],
})
```

### Genes DataFrame

| Column | Type | Required | Description |
|--------|------|----------|-------------|
| `chr` | str/int | Yes | Chromosome (accepts "1", "chr1", or 1). |
| `start` | int | Yes | Gene start position (bp). |
| `end` | int | Yes | Gene end position (bp). A row with `end` before `start` raises `ValidationError`. |
| `gene_name` | str | Yes | Gene symbol for display. |
| `gene_id` | str | No | Parent identifier shared with the exon frame. |
| `strand` | str | No | "+" or "-" for directional arrows. |
| `assembly` | str | No | Assembly the coordinates are in. Set on frames fetched from Ensembl; ignored when plotting. |

### Exons DataFrame

| Column | Type | Required | Description |
|--------|------|----------|-------------|
| `chr` | str/int | Yes | Chromosome. |
| `start` | int | Yes | Exon start position. |
| `end` | int | Yes | Exon end position. A row with `end` before `start` raises `ValidationError`. |
| `gene_name` | str | Yes | Parent gene symbol. |
| `gene_id` | str | No | Parent identifier in `genes_df`. |
| `strand` | str | No | "+" or "-" when known. |
| `assembly` | str | No | Assembly the coordinates are in. Set on frames fetched from Ensembl; ignored when plotting. |

When the gene table has a `gene_id` column, an exon with a parent ID can
only match that ID, even if zooming hides the parent. A missing exon parent
ID or an absent gene ID column allows matching by symbol.
An exon must fit within its parent on the same chromosome and
agree with its strand when both strands are known. Unmatched exons are not
drawn, and the plot warns once with a count and an example. If several genes
still match, the plot raises `ValidationError`.
Supply distinct `gene_id` values in both frames to resolve the ambiguity.

### Recombination DataFrame

| Column | Type | Required | Description |
|--------|------|----------|-------------|
| `pos` | int | Yes | Position (bp). |
| `rate` | float | Yes | Recombination rate (cM/Mb). A missing rate leaves a gap until the next position. |

### Recombination Map Files

The managed maps cover canine chromosomes. For other species, pass
`data_dir` to `load_recombination_map` or `recomb_data_dir` to the plotter.

A `recomb_data_dir` holds one tab-separated file per chromosome, named
`chr{N}_recomb.tsv` (`chr1_recomb.tsv`, `chrX_recomb.tsv`), with a header row:

| Column | Description |
|--------|-------------|
| `chr` | Chromosome number (without "chr" prefix) |
| `pos` | Position in base pairs |
| `rate` | Recombination rate (cM/Mb) from this row's `pos` to the next row's; the last row's rate is not drawn |
| `cM` | Cumulative genetic distance (optional, not used for plotting) |

```text
chr     pos     rate    cM
1       10000   0.5     0.005
1       20000   1.2     0.017
1       30000   0.8     0.025
```

### Fine-mapping DataFrame

| Column | Type | Required | Description |
|--------|------|----------|-------------|
| `chr` | str or int | Yes, unless `FinemappingInput(chrom_col=None)` | Chromosome. |
| `pos` | int | Yes | Variant position. |
| `pip` | float | Yes | Posterior inclusion probability (0-1). |
| `cs` | int | No | Credible set assignment. Zero and missing values indicate unassigned variants. IDs must fit a signed 64-bit integer. |

### eQTL DataFrame

| Column | Type | Required | Description |
|--------|------|----------|-------------|
| `chr` | str or int | Yes, unless `EqtlInput(chrom_col=None)` | Chromosome. |
| `pos` | int | Yes | Variant position. |
| `p_value` | float | Yes | Association p-value. |
| `gene` | str | With `EqtlInput(gene=...)` | Target gene symbol the panel filters on. |
| `effect_size` | float | No | Effect size for color coding. A missing effect keeps the point visible with a neutral marker. |

### PheWAS DataFrame

| Column | Type | Required | Description |
|--------|------|----------|-------------|
| `phenotype` | str | Yes | Phenotype name. |
| `p_value` | float | Yes | Association p-value. |
| `category` | str | No | Phenotype category for grouping/coloring. |
| `effect_size` | float | No | Effect size for direction markers. |

```python
phewas_df = pd.DataFrame({
    "phenotype": ["Height", "BMI", "T2D"],
    "p_value": [1e-15, 0.05, 1e-8],
    "category": ["Anthropometric", "Anthropometric", "Metabolic"],
})
```

### Forest Plot DataFrame

| Column | Type | Required | Description |
|--------|------|----------|-------------|
| `study` | str | Yes | Study or phenotype name. |
| `effect` | float | Yes | Effect size (beta, OR, HR). |
| `ci_lower` | float | Yes | Lower confidence interval bound. |
| `ci_upper` | float | Yes | Upper confidence interval bound. |
| `weight` | float | No | Study weight (affects marker size). |

```python
forest_df = pd.DataFrame({
    "study": ["Study A", "Study B", "Meta-analysis"],
    "effect": [0.45, 0.52, 0.46],
    "ci_lower": [0.30, 0.35, 0.40],
    "ci_upper": [0.60, 0.69, 0.52],
    "weight": [25, 35, 100],
})
```

---

## Species Support

| Species | Recombination | LD Flag | Builds |
|---------|--------------|---------|--------|
| Canine | Built-in (auto-download) | `--dog` | CanFam3.1, CanFam4 |
| Feline | User-provided | `--chr-set 18` | FelCat9 |
| Custom | User-provided | User config | Any |

### Canine

```python
# CanFam3.1 (default)
plotter = LocusZoomPlotter(species="canine")

# CanFam4 with automatic liftover
plotter = LocusZoomPlotter(species="canine", genome_build="canfam4")
```

Genome-wide plots lay out the species' chromosomes, here 1 to 38 and X:

![Canine Manhattan and QQ plot across 38 autosomes and X](../examples/matplotlib/manhattan_qq_canine.png)

Recombination maps from [Campbell et al. 2016](https://github.com/cflerin/dog_recombination)
are automatically downloaded on first use (~50MB), into
`recombination_maps` under the platform cache. The CanFam3.1 to CanFam4
liftover chain downloads into a `liftover` directory beside it, so replacing a
map set never touches the chain; [CONFIGURATION.md](CONFIGURATION.md#cache-location)
lists every cache folder. Managed maps requested in another assembly
without a registered conversion are skipped with a build-unavailable warning.

An explicit `recomb_data_dir` is caller-owned, read-only and already in the
requested build. This works for every species, including `species=None`, and
requires only the chromosomes used by the plot. No automatic liftover runs on
caller maps.

### Feline

Canine is the only species with built-in maps. Any other species plots its
recombination overlay from data you supply, either per plot with `recomb_df` or
from a directory of `chr{N}_recomb.tsv` files with `recomb_data_dir`.

```python
plotter = LocusZoomPlotter(species="feline")

# Provide recombination data per-plot
fig = plotter.plot(
    gwas_df, chrom=1, start=1e6, end=2e6,
    panels=PanelInputs(recomb_df=my_feline_recomb_df),
)
```

### Custom Species

```python
plotter = LocusZoomPlotter(
    species=None,
    recomb_data_dir="/path/to/recomb_maps/",
)
```

Recombination maps must be named `chr{N}_recomb.tsv`.

### Automatic Gene Annotations from Ensembl

Instead of providing your own `genes_df`, enable automatic fetching from Ensembl:

```python
plotter = LocusZoomPlotter(species="human", auto_genes=True)
fig = plotter.plot(gwas_df, chrom=1, start=1000000, end=2000000)
# Gene track populated automatically from Ensembl
```

Genes come back with their exons, so the automatic track draws intron and exon
structure rather than a plain rectangle per gene. Passing your own `exons_df`
overrides the fetched one.

**Supported Species:**

| Alias | Ensembl Name |
|-------|--------------|
| human | homo_sapiens |
| mouse | mus_musculus |
| rat | rattus_norvegicus |
| canine, dog | canis_lupus_familiaris |
| feline, cat | felis_catus |

Any valid Ensembl species name also works for annotation (e.g., `sus_scrofa`
for pig). Registered Ensembl names are aliases of their species records, so
`canis_lupus_familiaris` receives the same PLINK flags as `canine`.

LD calculation requires known chromosome-set flags. Unknown PLINK support raises
an error; supply a `Species` record with explicit `plink_flags` when adding a
species. An empty tuple explicitly selects PLINK's human defaults, while `None`
means support is unknown. Relative reference, working-directory and executable
paths resolve against the caller's directory before PLINK starts. Bare executable
names search PATH.

`calculate_ld` and `calculate_pairwise_ld` create a separate subdirectory for
each run under `working_dir`. The files stay there for inspection, even if
PLINK fails. Omit `working_dir` to clean up the files automatically.

**Region Limit:** Maximum 5Mb per request (Ensembl API limitation). For larger regions, provide `genes_df` directly.

**Genome Build:** Genes are fetched in the build you set, from whichever source can serve it. CanFam3.1, CanFam4 and FelCat9 come from UCSC's `ncbiRefSeq` track; every other build comes from Ensembl.

| `genome_build` | Source | Assembly returned |
|----------------|--------|-------------------|
| `canfam3.1` (canine default) | UCSC `ncbiRefSeq` | CanFam3.1 |
| `canfam4`, `UU_Cfam_GSD_1.0` | UCSC `ncbiRefSeq` | UU_Cfam_GSD_1.0 |
| `felCat9` (feline default) | UCSC `ncbiRefSeq` | Felis_catus_9.0 |
| anything else | Ensembl REST | Ensembl's current assembly for the species |

Ensembl serves exactly one reference assembly per species and answers a request naming any other with that same assembly and an HTTP 200, so it cannot supply the three retired builds and will not say so. Its dog is `ROS_Cfam_1.0` and its cat is `F.catus_Fca126_mat1.0`. Release 116 was the last on the legacy REST platform and the archive REST hosts redirect to a help page, so those builds have no Ensembl source at any URL.

Both sources return the same columns, including an `assembly` column naming the assembly each row is in. On the Ensembl path, a `genome_build` that disagrees with what Ensembl served warns with a `UserWarning` naming both assemblies, since the coordinates will be off by hundreds of kilobases with nothing in the figure to show it. `genome_build` may also be an INSDC accession such as `GCA_018350175.1`. pyLocusZoom then asks Ensembl's `/info/assembly` endpoint which assembly the species is served on, and stays silent when the accession is that assembly's. The lookup works for every Ensembl species and runs once per species in a session. If it fails, the accession counts as a mismatch and the warning is raised.

UCSC's `ncbiRefSeq` is a transcript-level track. Overlapping transcripts with
the same symbol and strand form one gene row. Disjoint loci and opposite
strands stay separate, even if they share a symbol. The default
`biotype="protein_coding"` filter keeps genes with at least one `NM_` or
`XM_` transcript. The 5Mb region limit applies only to Ensembl.

`genome_build` also selects the recombination map, where CanFam3.1 and CanFam4 are both supported.
With `species=None`, automatic gene lookup needs a supported UCSC genome
build. Otherwise, pass `genes_df` or leave `auto_genes` off.

**Error Handling:** A source failure raises `EnsemblAPIError` or `UCSCAPIError`, both catchable as `ReferenceAPIError`. Under `auto_genes=True` the plotter catches it, warns, and draws the plot without the gene track.

**Cache Location:** each source caches under its own folder of the platform
cache, `ensembl/{ensembl_species}/` or `ucsc/{ucsc_genome}/`, so a region
fetched from Ensembl and the same region fetched from UCSC never collide; see
[CONFIGURATION.md](CONFIGURATION.md#cache-location) for the base directory on
each platform. A CanFam3.1 or FelCat9 plot caches under `ucsc/canFam3/` or
`ucsc/felCat9/`, not under `ensembl/`. Each entry atomically publishes one ZIP containing both gene and exon CSVs.
Older separate CSV pairs become cache misses and are fetched again; clearing the
cache removes both formats. The returned count is files removed, one per new entry.
Gene and exon identifiers keep leading zeros and literal names such as `NA`.
Missing annotation text is returned as an empty string on both fresh and cached reads.

```python
# Clear cache when needed
from pylocuszoom import clear_gene_cache, get_ensembl_species_name

clear_gene_cache("ensembl")  # Every species cached from Ensembl
clear_gene_cache("ensembl", cache_species=get_ensembl_species_name("human"))
clear_gene_cache("ucsc", cache_species="canFam3")
```

The species subdirectory is named the way the source names it, so an Ensembl
one is `homo_sapiens` rather than `human`; `get_ensembl_species_name` resolves
an alias to it.

**Fetching genes without plotting:** `get_genes_for_build` returns the genes
and the exons for a region, going through the same cache the plotter uses.
`source_for` turns a species and a build into the source that can serve them,
and is the one place either is interpreted.

```python
from pylocuszoom import get_genes_for_build, source_for

genes_df, exons_df = get_genes_for_build(
    source_for("canine", "canfam3.1"), chrom=1, start=1_000_000, end=2_000_000
)
```

The result is a named tuple, so `annotations.genes` and `annotations.exons`
also work. Both frames are cached together, so a second call for the same
region makes no request at all.

**Note:** Recombination rates are NOT available from Ensembl for most species. Continue to provide recombination maps separately.

---

## Recipes & Examples

### Plot Without LD (No PLINK)

```python
fig = plotter.plot(
    gwas_df,
    chrom=1, start=1e6, end=2e6,
    # No LDConfig: neither a lead nor an LD source
)
```

All SNPs will be gray.

### Pre-computed LD

```python
from pylocuszoom import LDConfig

# LD already in the DataFrame: each SNP's r² with the lead
gwas_df = pd.DataFrame({
    "chr": [1] * 5,
    "pos": [1000000, 1000500, 1001000, 1001500, 1002000],
    "p_value": [0.05, 1e-4, 1e-8, 1e-6, 0.01],
    "rs": ["rs1", "rs2", "rs3", "rs4", "rs5"],
    "r2": [0.2, 0.6, 1.0, 0.8, 0.1],
})

fig = plotter.plot(
    gwas_df,
    chrom=1, start=999_000, end=1_003_000,
    ld=LDConfig(lead_pos=1001000, ld_col="r2"),  # Use pre-computed LD
)
```

### Summary Statistics on Another Build

Summary statistics stay on the build they were computed on. To draw them over
another build's genes, give the plotter the target build and `plot()` a chain
from the sumstats build to it. `gwas_df`, `start`, `end` and `ld.lead_pos` are
then source-build coordinates; gene, eQTL and fine-mapping frames are
target-build. The window keeps the requested margins around the outermost
lifted SNPs. `plot_stacked()` takes the same `liftover` and lifts every frame;
its window spans the lifted SNPs of all panels. The config is validated in
source-build coordinates before anything is lifted. A lead that does not lift,
that lifts outside the window, or that is not a SNP of the data and lifts onto
another SNP's position is auto-detected instead, with a `UserWarning` naming
its source-build position; it is an error when `ld_reference_file` needs it.

```python
from pylocuszoom import LDConfig, LiftoverConfig, LocusZoomPlotter

plotter = LocusZoomPlotter(species="canine", genome_build="canfam4")
fig = plotter.plot(
    canfam3_gwas_df,
    chrom=12, start=33_000_000, end=34_000_000,
    ld=LDConfig(lead_pos=33_500_000, ld_col="R2"),
    liftover=LiftoverConfig(chain_path="canFam3ToCanFam4.over.chain.gz"),
)
```

pyliftover positions are 0-based; the lift converts to and from the 1-based
positions in `gwas_df`. A SNP is kept only when it lifts to exactly one locus on
the same chromosome, and the lead highlight follows it. If two SNPs lift to
the same position, the selected source SNP remains the lead for PLINK.
Recombination rates are drawn only where both consecutive interval boundaries
survive the lift in a consistent direction. PLINK's numeric X codes
(canine 39 and 41, feline 19 and 21) and `XY` are queried as `chrX`. To see
what was dropped, call `liftover_region` yourself:

```python
from pyliftover import LiftOver
from pylocuszoom import liftover_region

lift = liftover_region(
    region_df, chrom=12, lifter=LiftOver("canFam3ToCanFam4.over.chain.gz"),
    lead_pos=33_500_000, build=plotter.genome_build,
)
lift.n_lifted, lift.n_unmapped, lift.n_multimapped, lift.n_cross_chrom
```

### Save in Multiple Formats

```python
# High-resolution PNG
fig.savefig("plot.png", dpi=300, bbox_inches="tight")

# Vector PDF for publication
fig.savefig("plot.pdf", bbox_inches="tight")

# SVG for web
fig.savefig("plot.svg", bbox_inches="tight")
```

### Logging

Logging is off by default. Turn it on, at a level, with `enable_logging`:

```python
from pylocuszoom import enable_logging

enable_logging("DEBUG")
```

`enable_logging` adds its own stderr sink, and pyLocusZoom's records also reach
every sink without a filter. In a script that has not touched loguru, its
default stderr sink is still installed, so each line prints twice: once in
loguru's default format and once as `LEVEL | pylocuszoom | message`. Call
`logger.remove(0)` from loguru first to keep only the second, or skip
`enable_logging` and call `logger.enable("pylocuszoom")` to route the records
through your own sinks.

### Custom Significance Threshold

`genomewide_threshold` sets where that plotter draws its significance line.
`LocusZoomPlotter`, `ManhattanPlotter`, `MiamiPlotter`, `StatsPlotter`, and
`ColocPlotter` all take it. `ColocPlotter` also takes `eqtl_threshold` for its
horizontal line. It applies to the plot families that have a significance line; QQ plots
(`plot_qq`) and forest plots (`plot_forest`) do not draw one and ignore it.

```python
# Suggestive threshold
plotter = LocusZoomPlotter(
    species="canine",
    genomewide_threshold=1e-5,
)
```

Every plot method with a significance line also takes a per-call threshold
argument. Omit it to inherit the plotter's default for that line, pass a
p-value to override it for one call, or pass `None` to draw no line.
Every active threshold must be a finite real number in `(0, 1]`. This includes
the optional Manhattan suggestive line, which has no inherited default. The
argument is not spelled the same way everywhere, and two methods do not take
one at all:

| Method | Per-call argument |
|--------|-------------------|
| `LocusZoomPlotter.plot` | `significance_threshold` |
| `LocusZoomPlotter.plot_stacked` | `significance_threshold` |
| `ManhattanPlotter.plot_manhattan` | `significance_threshold` |
| `ManhattanPlotter.plot_manhattan_stacked` | `significance_threshold` |
| `ManhattanPlotter.plot_manhattan_qq` | `significance_threshold` |
| `ManhattanPlotter.plot_manhattan_qq_stacked` | `significance_threshold` |
| `StatsPlotter.plot_phewas` | `significance_threshold` |
| `MiamiPlotter.plot_miami` | `top_threshold` and `bottom_threshold` |
| `ColocPlotter.plot_coloc` | `gwas_threshold` and `eqtl_threshold` |
| `ManhattanPlotter.plot_qq` | none |
| `StatsPlotter.plot_forest` | none |

```python
plotter = ManhattanPlotter(genomewide_threshold=1e-5)

plotter.plot_manhattan(df)                                # line at 1e-5
plotter.plot_manhattan(df, significance_threshold=5e-8)   # line at 5e-8
plotter.plot_manhattan(df, significance_threshold=None)   # no line

# Miami names one threshold per panel, not significance_threshold
miami = MiamiPlotter(genomewide_threshold=1e-5)
miami.plot_miami(top_df, bottom_df, top_threshold=5e-8, bottom_threshold=None)
```

### Large Datasets with PySpark

```python
from pylocuszoom import LocusZoomPlotter, to_pandas

# Automatic conversion
fig = plotter.plot(spark_df, chrom=1, start=1e6, end=2e6)

# Manual conversion with sampling
pandas_df = to_pandas(spark_df, sample_size=100000)
fig = plotter.plot(pandas_df, chrom=1, start=1e6, end=2e6)
```

---

## Troubleshooting

### PLINK Not Found

```text
PlinkError: PLINK not found. Install PLINK 1.9 or specify plink_path.
```

Install PLINK 1.9 and add to PATH, or specify:

```python
plotter = LocusZoomPlotter(plink_path="/path/to/plink")
```

### Missing Recombination Maps

The first canine plot triggers an automatic download. If it fails:

```python
from pylocuszoom import download_canine_recombination_maps
download_canine_recombination_maps()
```

### Figures in Jupyter

pyLocusZoom changes no notebook display setting. A matplotlib figure is a
pyplot figure, so the inline backend shows it when the cell ends; ending the
cell with `fig` as well shows it a second time. A plotly figure shows as the
cell's last expression or through `fig.show()`. A bokeh figure shows through
`bokeh.io.show(fig)` after one `bokeh.io.output_notebook()` call.

### LD Calculation Fails

When LD cannot colour a panel (PLINK finds no pairs for the lead, or the
reference panel names a variant twice), the plot is drawn without LD colouring
and one `UserWarning` names the panel and the reason. A GWAS frame without its
SNP-id column raises `ValidationError` before any PLINK call, and a PLINK
failure (not found, non-zero exit, timeout) raises `PlinkError`. Ensure:

1. GWAS DataFrame has `rs` column (or specify `rs_col`)
2. SNP IDs match those in PLINK fileset
3. Lead SNP exists in both datasets

---

## API Stability

`pylocuszoom.__all__` exports two tiers. Both work and both are tested; they
differ in what a minor release is allowed to do to them. `__all__` in
`pylocuszoom/__init__.py` is written in the same two blocks.

### Core

The plot families, the values you hand them, the loaders that produce those
values, and the errors they raise. These follow semantic versioning: a break
here means a major release, with a CHANGELOG entry and a migration note.

| Group | Names |
|-------|-------|
| Plotters | `LocusZoomPlotter`, `ManhattanPlotter`, `MiamiPlotter`, `StatsPlotter`, `LDHeatmapPlotter`, `ColocPlotter` |
| Plot configuration | `ColumnConfig`, `DisplayConfig`, `GenomeWideConfig`, `GenomeWideStyle`, `LDConfig`, `LiftoverConfig`, `PanelInputs`, `EqtlInput`, `FinemappingInput`, `LDHeatmapInput`, `ColocConfig` |
| Column vocabulary | `Canonical` |
| GWAS loaders | `load_gwas`, `load_plink_assoc`, `load_regenie`, `load_bolt_lmm`, `load_gemma`, `load_saige`, `load_gwas_catalog` |
| eQTL loaders | `load_gtex_eqtl`, `load_eqtl_catalogue`, `load_matrixeqtl` |
| Fine-mapping loaders | `load_susie`, `load_finemap`, `load_caviar`, `load_polyfun` |
| Gene annotation loaders | `load_gtf`, `load_bed`, `load_ensembl_genes` |
| Species | `Species`, `resolve_species` |
| Logging | `enable_logging`, `disable_logging` |
| Exceptions | `PyLocusZoomError`, `ValidationError`, `DataDownloadError`, `EmptyLDOutputError`, `EnsemblAPIError`, `OptionalDependencyMissing`, `ReferenceAPIError`, `UCSCAPIError`, `PlinkError`, `PheWASValidationError`, `ForestValidationError`, `EQTLValidationError`, `FinemappingValidationError`, `LoaderValidationError`, `LDUnavailableError`, `RecombinationMapNotFound` |
| Metadata | `__version__` |

### Toolbox

Internals that are useful on their own and exported because somebody wanted
them. None is deprecated and none is dead, but any of them may change shape or
move between minor releases. Building on one is fine; pin the version if you
do, and open an issue so the name can be promoted to core.

| Group | Names |
|-------|-------|
| Backends | `BackendType`, `get_backend` |
| Colours | `get_ld_color`, `get_ld_bin`, `get_ld_color_palette`, `get_phewas_category_color`, `get_phewas_category_palette`, `LEAD_SNP_COLOR`, `PHEWAS_CATEGORY_COLORS` |
| LD | `calculate_ld`, `calculate_pairwise_ld` |
| SNP labels | `add_snp_labels`, `adjust_snp_labels` |
| Gene track | `get_nearest_gene` |
| Gene reference routing | `get_genes_for_build`, `source_for`, `clear_gene_cache`, `get_ensembl_species_name` |
| Recombination maps | `download_canine_recombination_maps`, `ensure_recomb_maps`, `get_recombination_rate_for_region`, `load_recombination_map` |
| Liftover | `CoordinateLifter`, `liftover_region`, `RegionLiftResult` |
| eQTL helpers | `filter_eqtl_by_gene`, `filter_eqtl_by_region`, `prepare_eqtl_for_plotting`, `get_eqtl_genes`, `calculate_colocalization_overlap` |
| Fine-mapping helpers | `filter_finemapping_by_region`, `filter_by_credible_set`, `get_credible_sets`, `get_top_pip_variants`, `prepare_finemapping_for_plotting` |
| DataFrame helpers | `to_pandas` |

---

## See Also

- [Code Map](CODEMAP.md) - Architecture and source code navigation
- [Example Notebook](../examples/getting_started.ipynb) - Interactive tutorial
- [GitHub Issues](https://github.com/michael-denyer/pylocuszoom/issues) - Bug reports
- [CHANGELOG](../CHANGELOG.md) - Version history
