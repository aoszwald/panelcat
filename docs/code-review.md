# Code review and validation

This pass covers application structure, startup, focused correctness fixes and server installation. It preserves the version-29 `.panel` list format and does not migrate or rewrite the stored panels. Existing uncommitted changes were used as the starting point; unrelated licence/data changes were left alone.

## Findings addressed

| Priority | Finding | Change |
| --- | --- | --- |
| High | `app.R` and `app_full.R` duplicated the UI and server, and maintenance duplicated the analysis algorithm again. Fixes had already diverged between them. | Thin entry points now call one shared app. UI, metric outputs, tables, uploads, analysis, references and maintenance have separate files. New analysis and UPDATE ALL use the same function. |
| High | Uploaded and newly analysed panels were appended with global assignments. Sessions shared those panels and did not reliably invalidate every dependent output. | Each session has a reactive panel catalogue. Public uploads/analyses stay in that session; saved starting panels are loaded once per worker. The public server never registers an update handler. |
| High | `GenomicFeatures` and its dependency tree loaded before the comparison UI. The maintenance app also attempted package installation at startup and could prepare references through lazy UI callbacks. | Startup loads only UI/data manipulation packages. References and genomics load on demand. Network access, package installation and reference writes are explicit maintenance operations. |
| High | ClinVar/COSMIC connections were not disconnected. Coordinate and ID columns were fetched in separate repeated queries, and table lookups assumed row position equalled SQLite rowid. | Read-only connections close with `on.exit`. Variant indices come from a single ordered query with real rowids and are cached. Analysis queries fetch each gene subset once and use DBI string quoting. |
| High | The variant-table “Hide masked” condition was reversed. New BED masks were not consistently converted from zero-based coordinates, unlike target files. Masked ClinVar counts were sometimes made as a one-column frame instead of a frequency table. | Masking now follows the checkbox. Shared BED parsing validates and converts targets and masks consistently. Explicit variant summaries handle masked, absent and empty variant subsets. Synthetic coordinates cover this behavior. |
| Medium | Latest-panel selection split at the first underscore, and empty/corrupt/incompatible catalogues could crash startup. Metric labels depended on the first loaded panel. | Timestamp suffix matching supports underscores. Invalid panels are reported and skipped. Metric definitions are explicit; an empty catalogue opens successfully. |
| Medium | Selecting the same panel for both scatter axes duplicated input rows and could produce a Cartesian join. The gene-search tab read the column-chart dataset selector. “Fold change” sorting referenced a nonexistent column name. Exon-table columns labelled as percentages showed fractions. | The scatter uses one table per axis. Each tab uses its own selector, the sort label maps to `FC`, and exon-table percentages use the 0–100 scale. |
| Medium | Positional list lookups treated element 10 as the creation timestamp; it is actually a mutation-rate metric. | Catalogue updates use named fields and reject duplicate names explicitly. |
| Medium | Some outputs interpolated uploaded values directly into HTML. The disclaimer was registered twice. | Stats use escaped Shiny tags; generated variant links encode their identifiers, other table columns are escaped, and one disclaimer is registered. |
| Medium | Seurat was installed for a single gene-symbol helper, which made one remote lookup per unmatched symbol. RefSeq preparation used an API moved out of GenomicFeatures. | Maintenance uses one HGNChelper mapping pass, retaining ambiguous/unmapped names, and calls `txdbmaker::makeTxDbFromGFF`. No saved panels are silently recalculated. |
| Medium | Installation was manual, startup could modify package libraries, and deployment instructions suggested giving the server write access to its app directory. | The Ubuntu installer prepares dependencies explicitly, deploys only selected files, separates code/data, limits the Shiny account to read access, backs up config and checks the app under its service account and over HTTP. |

## Startup measurement

Measured on the development machine with R 4.5.3 and the 13 current local panels, using three fresh R processes per version. The baseline was a copy of the user's working `app.R` before edits, not Git HEAD.

| Measurement | Before | After |
| --- | --- | --- |
| Three app-construction runs (seconds) | 12.225, 11.934, 11.916 | 2.331, 2.350, 2.390 |
| Median | 11.934 s | 2.350 s |

This is approximately **80% less time**, or **5.1 times faster**, to construct the app. It measures R package loading, reading the panel catalogue and building the Shiny app object. It does not measure browser/network latency, first plot rendering, or reference preparation. These are fresh R processes with normal OS filesystem caching, not cold disk boots. The earlier diagnostic attributed about 8.6 seconds to attaching GenomicFeatures after the other packages.

The new startup does not load GenomicFeatures, GenomicRanges, RSQLite, txdbmaker or Seurat. First use of a reference-dependent feature still pays its package/data loading cost. Reference objects are then cached per worker. Shiny Server's managed configuration retains the worker after first use to avoid idle cold starts.

Reproduce the new measurement with `Rscript scripts/benchmark_startup.R`. For another entry point, pass its path as the first argument.

## Validation

`Rscript tests/run_tests.R` runs 10 focused tests with 74 assertions, using temporary reference fixtures and bundled panels. It checks:

- Latest versions, underscore-containing panel names, empty/corrupt catalogues and compatibility checks.
- Identical contents for the 13 loaded local panels; duplicate/malformed uploads and unsafe names.
- Same-panel scatter row counts and BED coordinate/selection validation.
- Lazy caches, cache refresh, read-only SQLite access, missing references, masking, non-contiguous rowids and quoted gene queries.
- A complete synthetic new analysis with known exon/variant coverage and the existing list field order.
- Isolation between two Shiny sessions, reactive selector refresh, public maintenance denial, and rendered scatter/table outputs.
- Empty-installation rendering and fresh-process startup without genomics.

Additional manual `testServer` checks exercised column plots, gene plots, mutation-rate plots, panel inspection and exon tables with the local real data. A localhost HTTP smoke check returned 200 with the public UI and no maintenance button. Installer validation includes Bash syntax and nine dry-run/argument-validation checks. The installer performs its own service-user and HTTP checks when run on the target VM.

## Limits and follow-up

- A complete installation on a fresh Ubuntu 26.04.1 VM has not been run here. The installer targets amd64 and systemd, follows current CRAN/Posit instructions, and rejects other architectures/OS releases. It installs current compatible R packages, not a fully locked historical environment. A VM installation and a dependency lockfile would strengthen release reproducibility.
- Live RefSeq/ClinVar downloads and full COSMIC reprocessing have not been run against the large local datasets. Reference writers use temporary files and atomic renames, and ClinVar is checked against its published MD5. Updates across several reference files/panels are not a single transaction; if an update fails midway, new timestamped files may already exist. Review the error and restart/retry maintenance before publishing the refreshed catalogue.
- The tests validate application behavior and specific counting regressions, not the scientific validity of all coverage and mutation-rate calculations. Real-data Plotly bar rendering works but emits upstream warnings about a `mode` attribute; browser visual regression tests are not included.
- Historical mask coordinates cannot be inferred reliably from the stored lists. UPDATE ALL reuses stored normalised inputs. Reanalyse from the original target/mask files to apply the corrected BED convention.
- The processed-panel schema, database-version provenance, stale annotations, transcript/exon representation, scientific metric definitions and migration strategy remain for the later data-structure review. No existing `.panel` or prepared reference files were changed by this pass.

## External installation/API references

- [CRAN's Ubuntu installation instructions](https://cran.r-project.org/bin/linux/ubuntu/): Ubuntu 26.04 repository and R setup.
- [Posit's Shiny Server installation guide](https://docs.posit.co/shiny-server/#installation): Ubuntu binary, architecture, service and R requirements.
- [Bioconductor txdbmaker](https://bioconductor.org/packages/release/bioc/html/txdbmaker.html): supported RefSeq import API.
- [HGNChelper symbol checking](https://waldronlab.io/HGNChelper/reference/checkGeneSymbols.html): packaged symbol mapping and ambiguous matches.
