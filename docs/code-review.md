# Code review and validation

The initial refactor covered application structure, startup, focused correctness fixes and server installation while preserving version-29 files. The subsequent storage and installer pass is documented below and in [the format guide](panel-format.md). Original panel and reference files have not been overwritten. Measurements and validation counts in the initial sections refer to that first pass.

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
- The storage follow-up below now addresses schema/provenance, matching reference annotations and migration. A broader scientific review of the reference content and mutation-rate interpretation remains separate. No original `.panel` or prepared reference files were changed.

## External installation/API references

- [CRAN's Ubuntu installation instructions](https://cran.r-project.org/bin/linux/ubuntu/): Ubuntu 26.04 repository and R setup.
- [Posit's Shiny Server installation guide](https://docs.posit.co/shiny-server/#installation): Ubuntu binary, architecture, service and R requirements.
- [Bioconductor txdbmaker](https://bioconductor.org/packages/release/bioc/html/txdbmaker.html): supported RefSeq import API.
- [HGNChelper symbol checking](https://waldronlab.io/HGNChelper/reference/checkGeneSymbols.html): packaged symbol mapping and ambiguous matches.

## Storage and installer follow-up

Schema 1 separates metadata/provenance, normalized coordinates, compressed source attachments and results. New snapshots include exon/transcript mappings and reference SHA-256 hashes. A legacy adapter preserves old scientific values and keeps the original archive bytes; numerical inconsistencies and unverifiable historical inputs/references are exposed as notes. Unsupported or corrupt bundles fail validation. Reference-dependent views use the recorded version and never fall back to the newest database. Legacy export can add matching exon metadata as an explicitly linked derivative.

Panel, design and analysis identities are independent of export filenames. Selection uses embedded analysis dates, duplicate imports are idempotent, same-name histories can coexist, and saving refuses conflicting existing files. The offline tool audits, converts all historical versions to a separate directory, and extracts original inputs. Existing files need no immediate migration. SQLite catalogue storage remains deferred.

New calculation version `2.0.0` fixes missing zero counts for fully masked/no-mask genes, uses gene-keyed exon totals, deduplicates gene/variant identities and represents zero-denominator percentages as `NA`. Historical values are not repaired. The format guide describes retained scientific limitations, including exon spans versus strictly coding bases and the COSMIC frequency-sum interpretation.

### Follow-up measurements

Using three fresh R processes per configuration on this machine, with all 26 archives present and 13 latest snapshots selected:

| Catalogue | Runs (seconds) | Median |
| --- | --- | --- |
| Original archives, adapted and validated on startup | 5.033, 4.816, 4.811 | 4.816 s |
| Schema-1 copies produced by offline conversion | 2.650, 2.584, 2.572 | 2.584 s |

These measurements include runtime packages, catalogue loading/validation and UI construction, not browser rendering or reference-dependent features. No genomics namespace loaded at startup. Schema-1 copies here retain external exon references, matching the original archive completeness. The previous refactor's 2.350 s measurement read only the 13 newest files and did not perform the new provenance/integrity work. Legacy compatibility now reads historical metadata too and normalizes selected archives, so converting the catalogue avoids that extra startup cost. The original pre-refactor baseline was 11.934 s.

The 13 selected adapted snapshots occupy approximately 11.8 MiB versus 58.3 MiB for their original expanded R objects. This includes compressed legacy attachments but excludes optional reference caches. Embedded exon annotations add size. The first legacy exon export still pays the cost of loading/deriving metadata from the matching RefSeq; an enriched or newly analysed bundle avoids that dependency on later use.

### Follow-up verification

The full suite now has 17 tests and 201 passing assertions.

- Converted all 26 repository archives into a temporary directory, with no errors; verified preservation of gene metrics, inputs and original-archive extraction.
- Exercised schema/identity/integrity checks, zero/unknown counts, same-name history, embedded-date selection with invalid-latest fallback, and refusal to substitute missing/mismatched reference databases.
- Verified standalone embedded exon details, including RefSeq identifiers without standard transcript names, and idempotent re-export.
- Reanalysed CHPv2 against the installed real references in a temporary test session: 52 genes and 4,782 exon annotations, no numerical validation issues. No reference or catalogue writes occurred. This is a regression/smoke check, not validation of all biological assumptions.
- Preserved session isolation, reactive comparisons, empty-installation rendering and lazy startup tests.
- Installer Bash syntax and default/update/reinstall dry runs pass. A real runtime dependency rerun checked 80 loadable packages and performed no installation or repository lookup. Unit checks cover missing/broken transitive dependencies, minimum versions, explicit updates/reinstalls and clean-process load verification.

The Ubuntu installation failure was traced to missing `libuv1-dev`, now required by the current `fs` build and used transitively by Shiny and testthat. The installer installs and checks it, includes build tooling, and logs failed builds/load reports. It skips healthy R packages by default, keeps installed OS packages unless updates are requested (subject to dependency resolution), and reuses installed Shiny Server. `--update-packages` and `--reinstall-packages` explicitly select other R package modes. Full deployment on the user's Ubuntu VM still needs the rerun there; local dry runs do not establish that the VM installation succeeded.

Reference: [fs build configuration](https://raw.githubusercontent.com/r-lib/fs/main/configure), [Ubuntu 26.04 libuv development package](https://packages.ubuntu.com/resolute/libuv1-dev).
