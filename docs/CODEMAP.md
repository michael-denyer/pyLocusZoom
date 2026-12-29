# pyLocusZoom Code Map

Navigation between the architecture diagram and source code. Each component has a stable ID (`[1a]`, `[2b]`, …) that appears in the overview diagram and the reference tables below. Source references link to files instead of volatile line numbers.

## System Overview

An arrow from one component to another means the first imports the second.
Dotted arrows are protocol realisations, which need no import. The diagram
shows the main imports, not every one. It draws no arrows to exceptions [5a] or
logging [5b], for example, because many modules import them.

```mermaid
flowchart TB
    subgraph Layer1["🚀 Entry Points"]
        LZ["LocusZoomPlotter<br/><small>1a</small>"]
        MH["ManhattanPlotter<br/><small>1b</small>"]
        MI["MiamiPlotter<br/><small>1c</small>"]
        ST["StatsPlotter<br/><small>1d</small>"]
        HM["LDHeatmapPlotter<br/><small>1e</small>"]
        CP["ColocPlotter<br/><small>1f</small>"]
        LD_IN["load_gwas + loaders/<br/><small>1g</small>"]
    end

    subgraph Layer2["⚙️ Validation"]
        VD["ColumnSpec + check()<br/><small>2a</small>"]
        SCH["schemas: ColumnSpec contracts<br/><small>2b</small>"]
        CFG["Pydantic config models<br/><small>2c</small>"]
    end

    subgraph Layer3["🧠 Core Processing"]
        LDP["calculate_ld / PLINK, species<br/><small>3a</small>"]
        COL["colors (LD/eQTL/CS)<br/><small>3b</small>"]
        GT["gene_track layout<br/><small>3c</small>"]
        RC["recombination<br/><small>3d</small>"]
        MHP["manhattan prep<br/><small>3e</small>"]
        QQP["qq prep<br/><small>3f</small>"]
        FM["finemapping<br/><small>3g</small>"]
        GS["gene sources: reference_genes,<br/>ensembl, ucsc, cache<br/><small>3h</small>"]
        REND["panels/ + FigurePlan<br/><small>3i</small>"]
        SH["shared helpers: _data, _ld_enrichment,<br/>_liftover, labels, eqtl<br/><small>3j</small>"]
    end

    subgraph Layer4["🎨 Backends"]
        BP["PlotBackend Protocol<br/><small>4a</small>"]
        MB["MatplotlibBackend<br/><small>4b</small>"]
        PB["PlotlyBackend<br/><small>4c</small>"]
        BB["BokehBackend<br/><small>4d</small>"]
        HV["hover builders<br/><small>4e</small>"]
        CMP["composition<br/><small>4f</small>"]
        CO["_coerce<br/><small>4g</small>"]
        PL["plotly_layout<br/><small>4h</small>"]
    end

    subgraph Layer5["🔧 Infrastructure"]
        EX["Exceptions<br/><small>5a</small>"]
        LG["logging wrapper<br/><small>5b</small>"]
        UT["utils (to_pandas…)<br/><small>5c</small>"]
        HTTP["_http downloads<br/><small>5d</small>"]
    end

    LZ --> CFG
    LZ --> REND
    LZ --> SH
    LZ --> LDP
    LZ --> RC
    LZ --> GS
    LZ --> UT
    MH --> CFG
    MH --> MHP
    MH --> QQP
    MH --> REND
    MI --> CFG
    MI --> MHP
    MI --> REND
    ST --> VD
    ST --> REND
    HM --> CFG
    HM --> REND
    CP --> CFG
    CP --> REND
    LD_IN --> VD
    LD_IN --> SCH

    CFG --> SCH
    SCH --> VD
    MHP --> CFG
    MHP --> SCH

    REND --> CFG
    REND --> SH
    REND --> COL
    REND --> GT
    REND --> FM
    REND --> MHP
    REND --> BP
    REND --> CMP
    REND --> HV
    SH --> LDP
    SH --> COL
    RC --> SH
    RC --> HTTP
    GS --> HTTP

    CMP --> BP
    BP -.-> MB
    BP -.-> PB
    BP -.-> BB
    MB --> CMP
    PB --> CMP
    BB --> CMP
    MB --> HV
    PB --> HV
    BB --> HV
    PB --> CO
    BB --> CO
    PB --> PL

    %% Entry points — blue
    style LZ fill:#1565c0,stroke:#42a5f5,color:#ffffff
    style MH fill:#1565c0,stroke:#42a5f5,color:#ffffff
    style MI fill:#1565c0,stroke:#42a5f5,color:#ffffff
    style ST fill:#1565c0,stroke:#42a5f5,color:#ffffff
    style HM fill:#1565c0,stroke:#42a5f5,color:#ffffff
    style CP fill:#1565c0,stroke:#42a5f5,color:#ffffff
    style LD_IN fill:#1565c0,stroke:#42a5f5,color:#ffffff

    %% Validation — orange
    style VD fill:#d84315,stroke:#ff7043,color:#ffffff
    style SCH fill:#d84315,stroke:#ff7043,color:#ffffff
    style CFG fill:#d84315,stroke:#ff7043,color:#ffffff

    %% Core processing — green
    style LDP fill:#2e7d32,stroke:#66bb6a,color:#ffffff
    style COL fill:#2e7d32,stroke:#66bb6a,color:#ffffff
    style GT fill:#2e7d32,stroke:#66bb6a,color:#ffffff
    style RC fill:#2e7d32,stroke:#66bb6a,color:#ffffff
    style MHP fill:#2e7d32,stroke:#66bb6a,color:#ffffff
    style QQP fill:#2e7d32,stroke:#66bb6a,color:#ffffff
    style FM fill:#2e7d32,stroke:#66bb6a,color:#ffffff
    style GS fill:#2e7d32,stroke:#66bb6a,color:#ffffff
    style REND fill:#2e7d32,stroke:#66bb6a,color:#ffffff
    style SH fill:#2e7d32,stroke:#66bb6a,color:#ffffff

    %% Backends — pink
    style BP fill:#ad1457,stroke:#f06292,color:#ffffff
    style MB fill:#ad1457,stroke:#f06292,color:#ffffff
    style PB fill:#ad1457,stroke:#f06292,color:#ffffff
    style BB fill:#ad1457,stroke:#f06292,color:#ffffff
    style HV fill:#ad1457,stroke:#f06292,color:#ffffff
    style CMP fill:#ad1457,stroke:#f06292,color:#ffffff
    style CO fill:#ad1457,stroke:#f06292,color:#ffffff
    style PL fill:#ad1457,stroke:#f06292,color:#ffffff

    %% Infrastructure — purple
    style EX fill:#6a1b9a,stroke:#ab47bc,color:#ffffff
    style LG fill:#6a1b9a,stroke:#ab47bc,color:#ffffff
    style UT fill:#6a1b9a,stroke:#ab47bc,color:#ffffff
    style HTTP fill:#6a1b9a,stroke:#ab47bc,color:#ffffff
```

---

## [1] Entry Points

User-facing plotter classes and data loaders. Each plotter owns a single plot family and delegates to the backend layer.

| ID | Component | Description | File |
|----|-----------|-------------|-----------|
| 1a | LocusZoomPlotter | Regional association plots (single/stacked) | [plotter.py](../src/pylocuszoom/plotter.py) |
| 1b | ManhattanPlotter | Genome-wide Manhattan / QQ plots | [manhattan_plotter.py](../src/pylocuszoom/manhattan_plotter.py) |
| 1c | MiamiPlotter | Two-trait mirrored Manhattan plots | [miami_plotter.py](../src/pylocuszoom/miami_plotter.py) |
| 1d | StatsPlotter | PheWAS and forest plots | [stats_plotter.py](../src/pylocuszoom/stats_plotter.py) |
| 1e | LDHeatmapPlotter | Pairwise LD heatmaps | [ld_heatmap_plotter.py](../src/pylocuszoom/ld_heatmap_plotter.py) |
| 1f | ColocPlotter | Colocalisation scatter (GWAS × eQTL) | [coloc_plotter.py](../src/pylocuszoom/coloc_plotter.py) |
| 1g | load_gwas | Auto-detecting GWAS format loader | [loaders/gwas.py](../src/pylocuszoom/loaders/gwas.py) |
| 1g | LoaderSpec | Frozen per-format loader contract (separator, renames, p-value and first-present candidates, transform) driven by one `_load_tabular` engine | [loaders/_engine.py](../src/pylocuszoom/loaders/_engine.py) |

### File Loaders [1g]

Each static format is a `LoaderSpec` constant plus a thin public wrapper, `load_bed` and `load_caviar` included. Only `load_gtf` stays bespoke, because GTF attributes do not fit the table.

| Domain | Formats | Entry points |
|--------|---------|--------------|
| GWAS | PLINK, REGENIE, BOLT-LMM, GEMMA, SAIGE, GWAS Catalog | [loaders/gwas.py](../src/pylocuszoom/loaders/gwas.py) |
| eQTL | GTEx, eQTL Catalogue, MatrixEQTL | [loaders/eqtl.py](../src/pylocuszoom/loaders/eqtl.py) |
| Fine-mapping | SuSiE, FINEMAP, CAVIAR, PolyFun | [loaders/finemapping.py](../src/pylocuszoom/loaders/finemapping.py) |
| Genes | GTF, BED, Ensembl | [loaders/annotation.py](../src/pylocuszoom/loaders/annotation.py) |

---

## [2] Validation

One validation engine, driven declaratively. `validation.py` holds the rule vocabulary, a frozen `ColumnSpec` that declares each column once as a `Column`, and the `check(df, spec)` function that runs it, and knows no family. `schemas.py` holds every family contract as a value: a `*_LOAD` constant is the strict contract a loader applies, a `*_plot_spec` builder over the caller's column names the permissive one a plotter applies, and callers hand either to `check`. `resolve_column` owns the rule that a column the caller names must exist ([ADR-0010](adr/0010-strict-intake-boundary.md)). Plot options validate via Pydantic.

| ID | Component | Description | File |
|----|-----------|-------------|-----------|
| 2a | ColumnSpec | Frozen per-family validation contract (columns, ordering, non-empty, error class) | [validation.py](../src/pylocuszoom/validation.py) |
| 2a | Column | Every rule one column must satisfy: its domain (numeric, finite, whole, position or p-value), presence, nulls and bounds | [validation.py](../src/pylocuszoom/validation.py) |
| 2a | check | Runs a `ColumnSpec` against a DataFrame in fixed rule order | [validation.py](../src/pylocuszoom/validation.py) |
| 2a | resolve_column | Resolves a column the caller named, raising if the frame lacks it; only the canonical `rs`, `cs` and `category` defaults may be absent | [validation.py](../src/pylocuszoom/validation.py) |
| 2b | Canonical | The column names every loader emits and every plotter defaults to | [schemas.py](../src/pylocuszoom/schemas.py) |
| 2b | gwas_load_spec, GENES_LOAD, BED_LOAD, EQTL_LOAD, FINEMAPPING_LOAD | The strict contracts the loaders apply | [schemas.py](../src/pylocuszoom/schemas.py) |
| 2b | gwas_plot_spec, genomewide_coordinate_spec, GENES_PLOT, EXONS_PLOT, RECOMBINATION_PLOT, eqtl_plot_spec, finemapping_plot_spec | The plot-time contracts for the regional and genome-wide frames | [schemas.py](../src/pylocuszoom/schemas.py) |
| 2b | phewas_plot_spec, forest_plot_spec, coloc_plot_spec | The plot-time contracts for the statistical families | [schemas.py](../src/pylocuszoom/schemas.py) |
| 2b | P_VALUE_POLICY | Per family: whether zero is a valid p-value, and whether an invalid one drops its row or raises | [_data.py](../src/pylocuszoom/_data.py) |
| 2c | ColumnConfig, DisplayConfig, LDConfig, LiftoverConfig, PanelInputs, EqtlInput, FinemappingInput, LDHeatmapInput, ColocConfig | The values `plot()`, `plot_stacked()` and `plot_coloc()` take; each option is declared once, on the model that owns it | [config.py](../src/pylocuszoom/config.py) |
| 2c | PlotConfig, StackedPlotConfig | The composite `plot()` and `plot_stacked()` build from their arguments, holding the cross-model rules | [config.py](../src/pylocuszoom/config.py) |
| 2c | GenomeWideConfig | Column names and chromosome order the Manhattan, QQ and Miami methods take | [config.py](../src/pylocuszoom/config.py) |
| 2c | GenomeWideStyle | Palette, point, font and chromosome-axis styling the Manhattan, QQ and Miami methods take | [config.py](../src/pylocuszoom/config.py) |

---

## [3] Core Processing

Data transformation between validated input and backend-ready primitives.

| ID | Component | Description | File |
|----|-----------|-------------|-----------|
| 3a | calculate_ld | PLINK wrapper, lead-SNP R² | [ld.py](../src/pylocuszoom/ld.py) |
| 3a | find_plink | Locate PLINK executable | [ld.py](../src/pylocuszoom/ld.py) |
| 3a | Species, resolve_species | The one record a species resolves to, and the boundary parser every entry point calls | [species.py](../src/pylocuszoom/species.py) |
| 3a | GenomeBuild, resolve_build | The one record a genome build resolves to: assembly name, synonyms, UCSC gene genome, liftover chains, UCSC chromosome renames | [genome_build.py](../src/pylocuszoom/genome_build.py) |
| 3b | colors.py | The one owner of the palette: LD, eQTL, credible-set, PheWAS, gene-track, recombination, QQ and heatmap colours. No module outside `backends/` holds a hex literal, and `test_colors.py` fails if one appears | [colors.py](../src/pylocuszoom/colors.py) |
| 3b | get_ld_color | Map R² → hex colour | [colors.py](../src/pylocuszoom/colors.py) |
| 3b | get_credible_set_color | CS index → colour | [colors.py](../src/pylocuszoom/colors.py) |
| 3b | get_eqtl_color | eQTL effect size → colour | [colors.py](../src/pylocuszoom/colors.py) |
| 3c | assign_gene_positions | Overlap-free gene row layout | [gene_track.py](../src/pylocuszoom/gene_track.py) |
| 3c | compute_arrow_geometry | Strand-arrow tip positions and dimensions | [gene_track.py](../src/pylocuszoom/gene_track.py) |
| 3d | get_recombination_rate_for_region | Recomb rates for a region plus the row bracketing each edge, downloading and lifting managed maps; every reason there is none is a typed `PyLocusZoomError` | [recombination.py](../src/pylocuszoom/recombination.py) |
| 3d | download_canine_recombination_maps | Lazy-download bundled maps | [recombination.py](../src/pylocuszoom/recombination.py) |
| 3d | download_recombination_maps, RecombSource | Species-generic download, canonical member streaming and publication; the record carries everything that varies | [recombination.py](../src/pylocuszoom/recombination.py) |
| 3e | prepare_genomewide_frames | Genome-wide intake: column, p-value and position checks on the caller's names, then projection and cumulative-position prep against one shared `GenomeLayout` | [manhattan.py](../src/pylocuszoom/manhattan.py) |
| 3e | GenomeLayout | Chromosome order, offsets, colours, ticks, and x limits for every panel of a figure | [manhattan.py](../src/pylocuszoom/manhattan.py) |
| 3f | prepare_qq_data | Observed vs expected QQ data | [qq.py](../src/pylocuszoom/qq.py) |
| 3g | prepare_finemapping_for_plotting | PIP/credible-set prep | [finemapping.py](../src/pylocuszoom/finemapping.py) |
| 3h | GeneSource, GeneAnnotations, GENE_COLUMNS | The value types and frame schema both sources produce, in a leaf neither imports back | [_gene_source.py](../src/pylocuszoom/_gene_source.py) |
| 3h | source_for, get_genes_for_build | The build-to-source routing and the one fetch-and-cache orchestration | [reference_genes.py](../src/pylocuszoom/reference_genes.py) |
| 3h | ensembl_source, fetch_overlap_frames | Ensembl REST client | [ensembl.py](../src/pylocuszoom/ensembl.py) |
| 3h | ucsc_source, fetch_track_frames | UCSC track client, used for CanFam3.1, CanFam4 and FelCat9 | [ucsc.py](../src/pylocuszoom/ucsc.py) |
| 3h | gene cache | Atomic gene/exon archive cache shared by both gene sources | [_gene_cache.py](../src/pylocuszoom/_gene_cache.py) |
| 3j | AssociationSource, AssociationInput | Select each region once, retain row identity through liftover and resolve the lead after p-value filtering | [panels/association.py](../src/pylocuszoom/panels/association.py) |
| 3j | enrich_with_ld | Calls PLINK for lead-SNP R² and assigns values by SNP ID while preserving selected rows | [_ld_enrichment.py](../src/pylocuszoom/_ld_enrichment.py) |
| 3j | prepare_pvalue_data, absolute_positions, validate_threshold | P-value classification, one-based coordinate checks and significance line validation | [_data.py](../src/pylocuszoom/_data.py) |
| 3j | prepare_eqtl_for_plotting | eQTL panel prep | [eqtl.py](../src/pylocuszoom/eqtl.py) |
| 3j | calculate_colocalization_overlap | Significant coordinate overlap on chromosome and absolute position | [eqtl.py](../src/pylocuszoom/eqtl.py) |
| 3j | prepare_ld_matrix | Shared square-matrix and SNP-id validation for standalone and regional LD heatmaps | [_ld_matrix.py](../src/pylocuszoom/_ld_matrix.py) |
| 3j | select_label_candidates | Shared lead-proximity eligibility for regional and standalone SNP labels | [_label_data.py](../src/pylocuszoom/_label_data.py) |
| 3j | add_snp_labels | SNP label ranking and placement | [labels.py](../src/pylocuszoom/labels.py) |
| 3j | load_chain, chain_lifter, liftover_region, lift_window | The one chain loader (cached; registered chains come from `GenomeBuild.liftover_chains`) and the one lift path, shared by `plot()`, `plot_stacked()` and the recombination maps | [_liftover.py](../src/pylocuszoom/_liftover.py) |
| 3j | UNSET, resolve_threshold | The significance-threshold sentinel every threshold-bearing plotter uses, which keeps `None` meaning "draw no line" | [_plotter_utils.py](../src/pylocuszoom/_plotter_utils.py) |
| 3j | add_significance_line | The one dashed threshold line every panel draws, plus the Manhattan and QQ drawing constants | [panels/_shared.py](../src/pylocuszoom/panels/_shared.py) |
| 3i | Regional panels | The five regional panel value types, each with the `draw` method that draws it, one per module | [panels/](../src/pylocuszoom/panels/) |
| 3i | MiamiRequest, MiamiPanel, miami_plan | The Miami request the plotter resolves, the panel drawing one mirrored half with its annotations, and the plan builder | [panels/miami.py](../src/pylocuszoom/panels/miami.py) |
| 3i | ColocPanel | The colocalization scatter: `from_frames` validates and merges the two frames and resolves the lead, its label, the legend and the correlation, and `draw` reads only those fields | [panels/coloc.py](../src/pylocuszoom/panels/coloc.py) |
| 3i | LDHeatmapPanel | The standalone heatmap, built by the plotter and drawing itself | [panels/ld_heatmap.py](../src/pylocuszoom/panels/ld_heatmap.py) |
| 3i | FigurePlan, render_figure | The one figure model every family builds, and the only code above the backends that creates a figure or finalizes its layout | [_figure.py](../src/pylocuszoom/_figure.py) |
| 3i | PhewasPanel, ForestPanel | The PheWAS and forest panels, built through `from_frame`, each drawing itself | [panels/stats.py](../src/pylocuszoom/panels/stats.py) |
| 3i | QQPanelSpec | One typed QQ-panel request that draws itself, used by the standalone, side-by-side and stacked QQ panels | [panels/qq.py](../src/pylocuszoom/panels/qq.py) |
| 3i | ManhattanPanelSpec | One typed panel request over a `PreparedManhattan` (its frame, x and group columns and shared layout) that draws itself, plus the `stacked_manhattan_specs` builder, used by the standard, categorical and Miami panels, since a Miami plot is a mirrored Manhattan | [panels/manhattan.py](../src/pylocuszoom/panels/manhattan.py) |

### LD Colour Bins [3b]

```python
# from src/pylocuszoom/colors.py
LD_BINS: tuple[LDBin, ...] = (
    LDBin(0.8, "0.8 - 1.0", "#FF0000"),  # red
    LDBin(0.6, "0.6 - 0.8", "#FFA500"),  # orange
    LDBin(0.4, "0.4 - 0.6", "#00CD00"),  # green3
    LDBin(0.2, "0.2 - 0.4", "#00EEEE"),  # cyan2
    LDBin(0.0, "0.0 - 0.2", "#4169E1"),  # royalblue
)
LEAD_SNP_COLOR = "#7D26CD"
```

---

## [4] Backends

Rendering protocol plus three concrete implementations. Backends are discovered via a registry (`backends/__init__.py`). The protocol carries drawing primitives only; legend and recombination-overlay composition sits above it in `composition.py`, and the one optional capability, `SupportsSNPLabels`, is negotiated with a `@runtime_checkable` protocol.

| ID | Component | Description | File |
|----|-----------|-------------|-----------|
| 4a | PlotBackend | Protocol defining required methods | [base.py](../src/pylocuszoom/backends/base.py) |
| 4a | SupportsSNPLabels | The one optional `@runtime_checkable` capability, detected with `isinstance` | [base.py](../src/pylocuszoom/backends/base.py) |
| 4b | MatplotlibBackend | Static publication plots | [matplotlib_backend.py](../src/pylocuszoom/backends/matplotlib_backend.py) |
| 4c | PlotlyBackend | Interactive HTML with hover | [plotly_backend.py](../src/pylocuszoom/backends/plotly_backend.py) |
| 4d | BokehBackend | Dashboard-friendly interactive | [bokeh_backend.py](../src/pylocuszoom/backends/bokeh_backend.py) |
| 4e | hover | `HoverDataBuilder`, which returns `HoverData` (columns plus a `HoverRole` each), and the shared `plotly_hovertemplate` / `bokeh_tooltips` builders that format by role | [hover.py](../src/pylocuszoom/backends/hover.py) |
| 4f | composition | Legend, recombination-overlay, heatmap-highlight and LD-heatmap (`draw_ld_heatmap`) composition above the primitive seam | [composition.py](../src/pylocuszoom/backends/composition.py) |
| 4g | _coerce | Coercions out of matplotlib's vocabulary (figure sizing, marker area, scalar broadcast) shared by the interactive backends | [_coerce.py](../src/pylocuszoom/backends/_coerce.py) |
| 4h | plotly_layout | Plotly subplot geometry: the `_Panel` and `_SecondaryAxis` value types and pure layout helpers | [plotly_layout.py](../src/pylocuszoom/backends/plotly_layout.py) |

### Backend Capabilities

`SupportsSNPLabels` is the only `@runtime_checkable` protocol in
[base.py](../src/pylocuszoom/backends/base.py); gate on
`isinstance(backend, SupportsSNPLabels)`, never on the backend name.

| Protocol | matplotlib | plotly | bokeh |
|----------|:----------:|:------:|:-----:|
| `SupportsSNPLabels` | ✅ | ❌ | ❌ |

It needs adjustText, which has no plotly or bokeh equivalent. Every other
capability is a required `PlotBackend` method, because all three backends
implement it. The recombination
overlay is not a protocol: it composes above the seam in `composition.py` on top
of `create_twin_axis`. Hover and export are
not capabilities either. `scatter` takes `hover_data` on every backend:
matplotlib ignores it, and plotly and bokeh draw tooltips from it. A figure is
written with its own library's method, which gives PNG, PDF or SVG from
matplotlib and HTML from plotly and bokeh. A custom backend opts in by
implementing the methods and out by omitting them; see
[ARCHITECTURE.md](ARCHITECTURE.md#one-optional-capability).

---

## [5] Infrastructure

| ID | Component | Description | File |
|----|-----------|-------------|-----------|
| 5a | PyLocusZoomError | Exception hierarchy root | [exceptions.py](../src/pylocuszoom/exceptions.py) |
| 5b | enable_logging, disable_logging | The one switch for the package's loguru records, which import leaves disabled without touching the host's handlers | [logging.py](../src/pylocuszoom/logging.py) |
| 5c | to_pandas | PySpark → pandas bridge, called by every public plot method on the frames it is given | [utils.py](../src/pylocuszoom/utils.py) |
| 5c | normalize_chrom | Chromosome string normaliser | [utils.py](../src/pylocuszoom/utils.py) |
| 5c | normalize_chrom_series | Column-level chromosome normaliser | [utils.py](../src/pylocuszoom/utils.py) |
| 5d | stream_file, staged_path | The one HTTP download (retries, progress) into a path the caller keeps private, and the one temp-file-then-replace writer a caller publishes a single file through | [_http.py](../src/pylocuszoom/_http.py) |

### Exception Hierarchy [5a]

```text
PyLocusZoomError
├── ValidationError (also ValueError)
│   ├── EQTLValidationError
│   ├── FinemappingValidationError
│   ├── LoaderValidationError
│   ├── PheWASValidationError
│   ├── ForestValidationError
│   └── LDUnavailableError
├── OptionalDependencyMissing (also ImportError)
├── RecombinationMapNotFound (also FileNotFoundError)
├── PlinkError (also RuntimeError)
│   └── EmptyLDOutputError
└── DataDownloadError (also RuntimeError)
    └── ReferenceAPIError
        ├── EnsemblAPIError
        └── UCSCAPIError
```

---

## Data Flow: Regional Plot

```mermaid
sequenceDiagram
    box rgb(21, 101, 192) Entry
        participant U as User
        participant P as LocusZoomPlotter [1a]
    end
    box rgb(216, 67, 21) Validation
        participant C as PlotConfig [2c]
        participant V as validation.check [2a]
    end
    box rgb(46, 125, 50) Core
        participant A as AssociationSource [3j]
        participant E as enrich_with_ld [3j]
        participant L as calculate_ld [3a]
        participant R as render_figure [3i]
        participant G as panels [3i]
    end
    box rgb(173, 20, 87) Backend
        participant O as composition [4f]
        participant B as Backend [4a-d]
    end

    U->>P: plot(gwas_df, chrom, start, end, columns, display, ld, panels)
    P->>C: compose the config values
    C-->>P: PlotConfig
    P->>A: AssociationSource.select(gwas_df, region, columns, ld, label)
    A->>V: check(gwas_df, gwas_plot_spec)
    V-->>A: OK
    A-->>P: selected rows with stable keys
    P->>A: prepare after optional liftover
    A-->>P: AssociationInput with surviving lead
    P->>G: prepare optional panels

    opt LD from a PLINK fileset
        P->>E: enrich_with_ld(source, region)
        E->>L: calculate_ld(lead_snp)
        L-->>E: R² DataFrame
        E-->>P: rows with R2 assigned by SNP id
    end

    P->>G: AssociationPanel(prepared, ...)
    G-->>P: panel values
    P->>R: render_figure(backend, FigurePlan)
    R->>B: create_figure()
    activate B
    loop each panel
        R->>G: panel.draw(backend, ax)
        G->>B: scatter(), add_rectangle(), add_text(), ...
    end
    opt Recombination
        G->>O: render_recombination_overlay()
        O->>B: create_twin_axis(), fill_between(), line()
    end
    R->>B: finalize_layout()
    deactivate B
    R-->>P: figure
    P-->>U: figure
```

---

## Backend Registry [4a]

```mermaid
classDiagram
    class PlotBackend {
        <<Protocol>>
        +create_figure()
        +scatter()
        +axhline()
        +add_rectangle()
        +add_legend(entries)
        +add_heatmap(colorbar_label)
        +errorbar_h()
        +create_twin_axis()
        +add_region_highlight()
        +finalize_layout()
    }
    class SupportsSNPLabels {
        <<Protocol>>
        +add_snp_labels()
    }
    class composition {
        <<module>>
        +LegendEntry
        +ld_legend_entries()
        +threshold_legend_entries()
        +render_recombination_overlay()
        +heatmap_highlight_rects()
    }
    class hover {
        <<module>>
        +HoverDataBuilder
        +plotly_hovertemplate()
        +bokeh_tooltips()
    }
    class GenePanel {
        <<panel>>
        +from_genes()
        +draw()
    }
    class MatplotlibBackend
    class PlotlyBackend
    class BokehBackend

    PlotBackend <|.. MatplotlibBackend
    PlotBackend <|.. PlotlyBackend
    PlotBackend <|.. BokehBackend
    SupportsSNPLabels <|.. MatplotlibBackend
    composition ..> PlotBackend : draws
    GenePanel ..> PlotBackend : draws
    PlotlyBackend ..> hover : uses
    BokehBackend ..> hover : uses
```

---

## Public API Surface

Every name in `pylocuszoom.__all__`, grouped by the module that defines it.
`tests/test_docs_contract.py` fails when a name is added to `__all__` and not
listed here. [docs/USER_GUIDE.md](USER_GUIDE.md) is a curated guide, not a
complete reference; this table is the complete one. `__all__` is written in
two tiers, core and toolbox, tabulated under
[API Stability](USER_GUIDE.md#api-stability).

### Regional plots

| Name | Purpose |
|------|---------|
| `LocusZoomPlotter` | Regional association plot generator with LD coloring and annotations. |
| `ColumnConfig` | Chromosome, position, p-value and SNP id column names of a GWAS frame. |
| `DisplayConfig` | SNP labels, recombination overlay, automatic gene fetching and figure size. |
| `LDConfig` | Lead SNP and LD source: a pre-computed column or a PLINK fileset. |
| `LiftoverConfig` | Chain or lifter for plotting source-build sumstats on another build. |
| `PanelInputs` | Frames for the optional gene, eQTL, fine-mapping and LD-heatmap panels. |
| `EqtlInput` | The eQTL panel's frame, gene filter, threshold and chromosome column. |
| `FinemappingInput` | The fine-mapping panel's frame, credible-set column and chromosome column. |
| `LDHeatmapInput` | The LD heatmap panel's matrix, SNP ids, height and metric. |

### Manhattan and QQ plots

| Name | Purpose |
|------|---------|
| `ManhattanPlotter` | Manhattan and QQ plot generator for genome-wide visualizations. |
| `GenomeWideConfig` | Chromosome, position and p-value column names plus chromosome order, shared with `MiamiPlotter`. |
| `GenomeWideStyle` | Chromosome palette, point size and alpha, font sizes, tick step and rotation, and chromosome gap, shared with `MiamiPlotter`. |

### Miami plots

| Name | Purpose |
|------|---------|
| `MiamiPlotter` | Miami plot generator for comparing two GWAS datasets. |

### PheWAS and forest plots

| Name | Purpose |
|------|---------|
| `StatsPlotter` | Statistical visualization plotter for PheWAS and forest plots. |

### LD heatmaps

| Name | Purpose |
|------|---------|
| `LDHeatmapPlotter` | LD heatmap generator for pairwise LD visualization. |

### Colocalisation plots

| Name | Purpose |
|------|---------|
| `ColocPlotter` | Colocalization scatter plot generator. |
| `ColocConfig` | Column names, lead SNP, colouring, annotations and figure size of a colocalization plot. |

### File loaders

| Name | Purpose |
|------|---------|
| `load_bed` | Load gene annotations from BED file. |
| `load_bolt_lmm` | Load BOLT-LMM association results (.stats). |
| `load_caviar` | Load CAVIAR results (.set output file). |
| `load_ensembl_genes` | Load Ensembl BioMart gene export. |
| `load_eqtl_catalogue` | Load eQTL Catalogue format. |
| `load_finemap` | Load FINEMAP results (.snp output file). |
| `load_gemma` | Load GEMMA association results (.assoc.txt). |
| `load_gtex_eqtl` | Load GTEx eQTL significant pairs format. |
| `load_gtf` | Load gene annotations from GTF/GFF3 file. |
| `load_gwas` | Load GWAS results with automatic format detection. |
| `load_gwas_catalog` | Load GWAS Catalog summary statistics format. |
| `load_matrixeqtl` | Load MatrixEQTL output format. |
| `load_plink_assoc` | Load PLINK association results (.assoc, .assoc.linear, .assoc.logistic, .qassoc). |
| `load_polyfun` | Load PolyFun/SuSiE fine-mapping results. |
| `load_regenie` | Load REGENIE association results (.regenie). |
| `load_saige` | Load SAIGE association results. |
| `load_susie` | Load SuSiE fine-mapping results. |

### Column vocabulary

| Name | Purpose |
|------|---------|
| `Canonical` | The column names every loader emits and every plotter defaults to: `chr`, `pos`, `p_value`, `rs`. |

### eQTL helpers

| Name | Purpose |
|------|---------|
| `calculate_colocalization_overlap` | Find SNPs significant in both GWAS and eQTL. |
| `filter_eqtl_by_gene` | Filter eQTL data to a specific target gene. |
| `filter_eqtl_by_region` | Filter eQTL data to a genomic region. |
| `get_eqtl_genes` | Get list of unique genes in eQTL data. |
| `prepare_eqtl_for_plotting` | Prepare eQTL data for plotting. |

### Fine-mapping helpers

| Name | Purpose |
|------|---------|
| `filter_by_credible_set` | Filter to variants in a specific credible set. |
| `filter_finemapping_by_region` | Filter fine-mapping data to a genomic region. |
| `get_credible_sets` | Get list of unique credible set IDs. |
| `get_top_pip_variants` | Get top variants by posterior inclusion probability. |
| `prepare_finemapping_for_plotting` | Prepare fine-mapping data for plotting. |

### LD calculation

| Name | Purpose |
|------|---------|
| `calculate_ld` | Calculate LD (R²) between a lead SNP and all SNPs in a region. |
| `calculate_pairwise_ld` | Calculate pairwise LD matrix for a set of variants. |

### SNP labels

| Name | Purpose |
|------|---------|
| `add_snp_labels` | Add text labels to top SNPs in the regional plot. |
| `adjust_snp_labels` | Adjust SNP label positions to avoid overlaps. |

### Gene track

| Name | Purpose |
|------|---------|
| `get_nearest_gene` | Get the nearest gene name for a genomic position. |

### Recombination maps

| Name | Purpose |
|------|---------|
| `download_canine_recombination_maps` | Download canine recombination rate maps from Campbell et al. 2016. |
| `ensure_recomb_maps` | Ensure recombination maps are available, downloading if needed. |
| `get_recombination_rate_for_region` | Get recombination rate data for a genomic region, or raise why there is none. |
| `load_recombination_map` | Load recombination map for a specific chromosome. |

### Liftover

| Name | Purpose |
|------|---------|
| `CoordinateLifter` | Protocol for pyliftover's `convert_coordinate`; `pyliftover.LiftOver` satisfies it. |
| `liftover_region` | Lift one region's SNP positions to another build, dropping unclean hits. |
| `RegionLiftResult` | Lifted rows plus counts of SNPs dropped by reason. |

### Gene reference routing

| Name | Purpose |
|------|---------|
| `clear_gene_cache` | Clear one source's cached gene files. |
| `get_genes_for_build` | Get the gene annotations for a region from one source. |
| `source_for` | Pick the GeneSource that can serve this species and genome build. |

### Ensembl client

| Name | Purpose |
|------|---------|
| `get_ensembl_species_name` | Convert species alias to Ensembl species name. |

### Species

| Name | Purpose |
|------|---------|
| `Species` | Everything pyLocusZoom knows about one species: Ensembl name, PLINK flags, default build, chromosome order. |
| `resolve_species` | Resolve a species name or alias to its record; an unknown name becomes an Ensembl-only record. |

### Backends

| Name | Purpose |
|------|---------|
| `BackendType` | Literal type of the built-in backend names. |
| `get_backend` | Get a backend instance by name. |

### Colours

| Name | Purpose |
|------|---------|
| `get_ld_bin` | Get LD bin label for categorical coloring. |
| `get_ld_color` | Get LocusZoom-style color based on LD R² value. |
| `get_ld_color_palette` | Get color palette mapping bin labels to colors. |
| `get_phewas_category_color` | Get color for a PheWAS category by index. |
| `get_phewas_category_palette` | Get color palette mapping category names to colors. |

### Logging

| Name | Purpose |
|------|---------|
| `disable_logging` | Silence pyLocusZoom's records and remove the sink enable_logging added. |
| `enable_logging` | Send pyLocusZoom's records at a level and above to a sink. |

### Utilities

| Name | Purpose |
|------|---------|
| `to_pandas` | Convert DataFrame-like object to pandas DataFrame. |

### Exceptions

| Name | Purpose |
|------|---------|
| `DataDownloadError` | Raised when data download operations fail. |
| `EQTLValidationError` | Raised when eQTL DataFrame validation fails. |
| `EmptyLDOutputError` | Raised when PLINK succeeds but produces no LD pairs. |
| `EnsemblAPIError` | Raised when the Ensembl REST API is unreachable or returns an error. |
| `FinemappingValidationError` | Raised when fine-mapping DataFrame validation fails. |
| `ForestValidationError` | Raised when forest plot DataFrame validation fails. |
| `LDUnavailableError` | Raised when LD values cannot be matched to variants by id. |
| `LoaderValidationError` | Raised when loaded data fails validation. |
| `OptionalDependencyMissing` | Raised when a feature needs an optional extra that is not installed. |
| `PheWASValidationError` | Raised when PheWAS DataFrame validation fails. |
| `PlinkError` | Raised when PLINK subprocess fails. |
| `PyLocusZoomError` | Base exception for all pyLocusZoom errors. |
| `RecombinationMapNotFound` | Raised when there is no recombination map for a species or chromosome. |
| `ReferenceAPIError` | Raised when a reference-annotation API is unreachable or errors. |
| `UCSCAPIError` | Raised when the UCSC REST API is unreachable or returns an error. |
| `ValidationError` | Raised when input validation fails. Inherits ValueError for backward compat. |

### Package metadata and constants

| Name | Purpose |
|------|---------|
| `LEAD_SNP_COLOR` | Hex colour the plotters use for the lead SNP. |
| `PHEWAS_CATEGORY_COLORS` | Ordered colour cycle for PheWAS categories. |
| `__version__` | The installed package version. |

## Quick Navigation

| Area | Entry Point |
|------|-------------|
| Regional plots | [plotter.py](../src/pylocuszoom/plotter.py) |
| Manhattan / QQ | [manhattan_plotter.py](../src/pylocuszoom/manhattan_plotter.py) |
| Miami (two-trait) | [miami_plotter.py](../src/pylocuszoom/miami_plotter.py) |
| PheWAS / forest | [stats_plotter.py](../src/pylocuszoom/stats_plotter.py) |
| LD heatmap | [ld_heatmap_plotter.py](../src/pylocuszoom/ld_heatmap_plotter.py) |
| Colocalisation | [coloc_plotter.py](../src/pylocuszoom/coloc_plotter.py) |
| Data loaders | [loaders/](../src/pylocuszoom/loaders/) |
| DataFrame validator | [validation.py](../src/pylocuszoom/validation.py) |
| Pydantic config | [config.py](../src/pylocuszoom/config.py) |
| Backend protocol | [backends/base.py](../src/pylocuszoom/backends/base.py) |
| Colour scheme | [colors.py](../src/pylocuszoom/colors.py) |
| LD / PLINK | [ld.py](../src/pylocuszoom/ld.py) |
| Gene track layout | [gene_track.py](../src/pylocuszoom/gene_track.py) |
| Species records | [species.py](../src/pylocuszoom/species.py) |
| Genome-build records | [genome_build.py](../src/pylocuszoom/genome_build.py) |
| Recombination maps | [recombination.py](../src/pylocuszoom/recombination.py) |
| Gene reference routing | [reference_genes.py](../src/pylocuszoom/reference_genes.py) |
| Gene source value type | [_gene_source.py](../src/pylocuszoom/_gene_source.py) |
| Ensembl REST client | [ensembl.py](../src/pylocuszoom/ensembl.py) |
| UCSC gene client | [ucsc.py](../src/pylocuszoom/ucsc.py) |
| HTTP downloads | [_http.py](../src/pylocuszoom/_http.py) |
| Exceptions | [exceptions.py](../src/pylocuszoom/exceptions.py) |
