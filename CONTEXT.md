# pyLocusZoom — Domain & Design Context

Shared vocabulary for architecture work on pyLocusZoom. Names here are the ones
to use in design discussion, reviews, and ADRs so the language stays consistent.

Architecture terms follow the deep-module vocabulary — **module, interface,
depth, seam, adapter, port, leverage, locality**. Domain terms name the GWAS
visualization concepts the library renders. Settled decisions live in
[docs/adr/](docs/adr/); do not re-litigate them.

## Domain language

- **Regional association plot** — the core figure: `-log10(p)` against genomic
  position for a locus, optionally stacked with other panels.
- **Panel** — one horizontal band of a regional figure (association scatter, gene
  track, eQTL, fine-mapping, LD heatmap). A figure is an ordered list of panels.
- **Lead SNP** — the anchor variant of a locus; LD and colouring are computed
  relative to it.
- **LD (linkage disequilibrium)** — `r^2` of each variant to the lead SNP, binned
  into colour bands.
- **Recombination map** — cM/Mb rate track drawn on a secondary axis; canine maps
  auto-download and are lifted over between genome builds.
- **Liftover** — mapping coordinates between genome builds (CanFam3.1 → CanFam4).
- **eQTL / colocalization / fine-mapping (credible set) / PheWAS / forest /
  Manhattan / QQ / Miami** — the plot families, each with its own data intake and
  semantic renderer.

## Current seams

- **`PlotBackend` primitive protocol** (`backends/base.py`) — the external
  rendering seam. Structural (`typing.Protocol`); matplotlib, Plotly, and Bokeh
  are adapters. Documented public extension point via `@register_backend`.
- **Panels** (`panels/`) — each holds prepared data and has a `draw(backend, ax)`
  method that turns it into primitive calls on one axis (`AssociationPanel`,
  `GenePanel`, `ManhattanPanelSpec`, `QQPanelSpec`, `MiamiPanel`, `ColocPanel`,
  `PhewasPanel`, `ForestPanel`, `LDHeatmapPanel`).
- **`FigurePlan` + `render_figure`** (`_figure.py`, ADR-0007) — every plot family
  describes its figure as an ordered list of panels on a grid. `render_figure` is
  the only code above `backends/` that creates a figure, assigns its axes, or
  finalizes its layout.
- **`ColumnSpec` + `Column` + `check`** (`validation.py`) — the validation
  engine: a frozen contract that declares each column once (domain, presence,
  nulls, bounds) and orders pairs of columns, run in fixed order with every
  fault accumulated. Per-family `error_class`.
- **Family contracts** (`schemas.py`) — the `ColumnSpec`s of each DataFrame
  family, in two tiers: strict for a file a loader parsed (such as `EQTL_LOAD`
  and `gwas_load_spec`), more permissive for a frame the caller assembled (such
  as `GENES_PLOT` and `gwas_plot_spec`).
- **`prepare_pvalue_data`** (`_data.py`) — the p-value intake owner: drops or
  rejects invalid p-values and produces `neglog10p`. `P_VALUE_POLICY` states each
  family's rule. Its `allow_zero` distinguishes the Manhattan convention (0
  allowed, clipped) from the strict eQTL `(0, 1]` domain.
- **HTTP transport** (`_http.py`) — the single network seam. `stream_file` fetches
  recombination maps and liftover chains, `request_json` fetches Ensembl and UCSC
  annotations, and both retry the same way.
- **Gene `cache_dir` port** (`reference_genes.get_genes_for_build`) — injected
  cache directory, with `_gene_cache.py` as the only reader and writer.

### Load-bearing intake distinctions (not defects)

- **GWAS two-tier strictness** — load-time validation (`schemas.py`) is strict
  (numeric, `(0, 1]`, non-positive positions); plot-time validation
  (`gwas_plot_spec`) checks only columns + non-empty, deferring p-value
  policy to `prepare_pvalue_data` so the Manhattan `p=0` convention survives.
- **eQTL `gene` requirement** — required at load (multi-gene GTEx files keyed by
  gene) but optional at plot (frames may already be gene-filtered). Same
  intentional two-tier shape as GWAS.
- **Nulls are a load-time failure, not a plot-time one** — every load
  contract in `schemas.py` rejects nulls in the numeric columns it range-checks,
  so a malformed file fails at load with the offending column named. Plot-time intake stays
  lenient and filters nulls with a warning (`prepare_pvalue_data`,
  `prepare_eqtl_for_plotting`), because a frame reaching the plotter may have
  been assembled by the caller rather than loaded from a file.

## Deepenings from the design grill

Approved in a design grill and recorded in ADR-0004. The composition module, the
`CoordinateLifter` port, the capability protocol and the validation
engine/spec split have all shipped.

- **Composition module** (`backends/composition.py`, ADR-0004) — pure functions
  that drive backend primitives above the seam:
  - **`LegendEntry`** — backend-neutral legend spec (`label`, `color`, `marker`,
    `edgecolor`); drained through a single neutral `add_legend(entries)` primitive.
    Retires the five semantic legend methods.
  - **Secondary-axis handle** — opaque per-backend return of `create_twin_axis`.
    `line` and `fill_between` accept it in place of a panel, so one
    `render_recombination_overlay` serves every backend.
  - **Capability protocol** — `SupportsSNPLabels` is the one optional capability,
    checked with `isinstance`. Everything else is a required method.
- **`CoordinateLifter` port** (`_liftover.py`) — liftover seam matching
  pyliftover's `convert_coordinate`, so `LiftOver` needs no adapter, plus an
  in-memory test adapter; pure `liftover_region` and `lift_window`.
  Plus pure `ensure_recomb_header` for header detection.
- **Validation engine/spec split** (done) — `validation.py` is the engine and
  knows no family; `schemas.py` is the one table of per-family specs at both
  tiers. The `"pvalue"` domain of `Column` is the single owner of the strict
  `(0, 1]` policy, sharing `P_VALUE_MAX` with `prepare_pvalue_data`.
