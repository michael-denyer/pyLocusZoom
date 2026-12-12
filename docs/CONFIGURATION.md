# Configuration

pyLocusZoom is a Python library, so plot options are keyword arguments and
frozen config models passed to each plot call. Those are documented once, in
the [User Guide](USER_GUIDE.md#plotter-reference):
[`ColumnConfig`](USER_GUIDE.md#columnconfig),
[`DisplayConfig`](USER_GUIDE.md#displayconfig),
[`LDConfig`](USER_GUIDE.md#ldconfig),
[`LiftoverConfig`](USER_GUIDE.md#liftoverconfig),
[`PanelInputs`](USER_GUIDE.md#panelinputs),
[`GenomeWideConfig`](USER_GUIDE.md#genomewideconfig),
[`GenomeWideStyle`](USER_GUIDE.md#genomewidestyle) and
[`ColocConfig`](USER_GUIDE.md#colocconfig).

This page covers what is configured outside a plot call: the on-disk caches for
reference data, and the environment variables that move them.

There is no `.env` file and no runtime configuration file. The only
library-specific environment variable is `PYLOCUSZOOM_CACHE_DIR`, which
overrides the on-disk cache base directory.

## Cache Location

Recombination maps, liftover chains and gene annotations download once and are
cached under one base directory:

| Platform | Cache base directory |
| -------- | -------------------- |
| Any (`PYLOCUSZOOM_CACHE_DIR` set) | `$PYLOCUSZOOM_CACHE_DIR` (with `~` expanded), taking precedence over all platform defaults including Databricks `/dbfs` |
| Linux, macOS | `$XDG_CACHE_HOME/pylocuszoom`, or `~/.cache/pylocuszoom` when `XDG_CACHE_HOME` is unset |
| Windows | `%LOCALAPPDATA%\pylocuszoom`, or `~\AppData\Local\pylocuszoom` when `LOCALAPPDATA` is unset |
| Databricks (any machine where `/dbfs` exists) | `/dbfs/FileStore/reference_data`, whatever `XDG_CACHE_HOME` says (unless `PYLOCUSZOOM_CACHE_DIR` is set) |

Each kind of data has its own subfolder of the base:

| Subfolder | Contents |
| --------- | -------- |
| `recombination_maps/` | The managed recombination maps, downloaded on the first plot that needs them (canine only) |
| `liftover/` | Liftover chain files, such as the CanFam3.1 to CanFam4 chain the recombination maps are lifted through |
| `ensembl/{ensembl_species}/` | Genes and exons fetched from Ensembl, one ZIP per region; the folder is Ensembl's species name, such as `homo_sapiens` |
| `ucsc/{ucsc_genome}/` | Genes and exons fetched from UCSC for CanFam3.1, CanFam4 and FelCat9, such as `ucsc/canFam3/` |

Replacing the map set never touches the chains, and a region fetched from
Ensembl never collides with the same region fetched from UCSC.
`clear_gene_cache("ensembl")` or `clear_gene_cache("ucsc")` removes only that
source's annotation archives and legacy gene and exon CSVs with recognised
cache keys. Other files in the directory are left alone.
See [Automatic Gene Annotations](USER_GUIDE.md#automatic-gene-annotations-from-ensembl).

The base directory is resolved in one place,
[`utils._platform_cache_base()`](../src/pylocuszoom/utils.py).
[`recombination.get_default_data_dir()`](../src/pylocuszoom/recombination.py)
returns the map folder, and
[`_gene_cache.cache_root()`](../src/pylocuszoom/_gene_cache.py) the gene folders.

## Environment Variables

These are the only environment variables the library reads:

| Variable | Platform | Effect |
| -------- | -------- | ------ |
| `PYLOCUSZOOM_CACHE_DIR` | All | Moves the cache base directly to this path (expanding `~`). Takes precedence over `XDG_CACHE_HOME`, `LOCALAPPDATA`, and the shared Databricks `/dbfs/FileStore/reference_data` cache; recommended on multi-tenant Databricks clusters for per-user or per-job cache isolation. Empty values are treated as unset. |
| `XDG_CACHE_HOME` | Linux, macOS | Moves the cache base to `$XDG_CACHE_HOME/pylocuszoom`. Ignored on Windows, on Databricks, and when `PYLOCUSZOOM_CACHE_DIR` is set. |
| `LOCALAPPDATA` | Windows | Moves the cache base to `%LOCALAPPDATA%\pylocuszoom`. Ignored when `PYLOCUSZOOM_CACHE_DIR` is set. |

## Your Own Recombination Maps

To pre-download maps into a chosen directory, call
`download_canine_recombination_maps(output_dir="/path/to/maps")`. The directory
must be new, empty or hold only a previous map set; one holding other files
raises `ValidationError` and is left untouched. Publishing into an existing
directory replaces the canine map files and deletes any other `chr*_recomb.tsv`,
which is what the check protects: your own `chrX_recomb.tsv` beside the set is
refused, not deleted. A file of yours named like a canine map, such as
`chr1_recomb.tsv`, cannot be told from a map and is overwritten.

Passing `recomb_data_dir` to the plotter, or `data_dir` to the map helpers,
selects a read-only caller directory. It never downloads or replaces files there,
and its coordinates must already use the requested build. With no directory,
`ensure_recomb_maps()` manages the platform cache and may download built-in maps.
The file format is in
[Recombination Map Files](USER_GUIDE.md#recombination-map-files).

## Per-Environment Overrides

pyLocusZoom does not distinguish "development" vs "production" environments
at runtime — it is a library, not a service. There are no
`.env.development` / `.env.production` files and no `NODE_ENV`-style switch.

If you need per-environment behaviour, do it at the caller level, e.g.:

- Set `PYLOCUSZOOM_CACHE_DIR` to isolate cached reference data in a private
  directory on any platform (especially on multi-tenant Databricks clusters
  where `/dbfs/FileStore/reference_data` is shared).
- Set `XDG_CACHE_HOME` / `LOCALAPPDATA` per machine to control where
  reference data is cached when `PYLOCUSZOOM_CACHE_DIR` is unset.
- Pre-download canine maps with `download_canine_recombination_maps(output_dir=...)`,
  then pass that directory as `recomb_data_dir` to the plotter. Caller maps must
  already use the requested genome build.
- On Databricks, `/dbfs/FileStore/reference_data` is selected automatically
  unless `PYLOCUSZOOM_CACHE_DIR` is set.

The settings in `pyproject.toml` (pytest, ruff, coverage) affect only
contributors; [DEVELOPMENT.md](DEVELOPMENT.md) covers them.
