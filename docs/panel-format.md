# Portable panel bundles and migration

PanelCat continues to exchange one `.panel` file per analysis. The file is a gzip-compressed RDS object, written with R serialization version 2. Schema 1 uses base R lists, data frames, vectors and raw attachments. Reading its saved results does not require tibble, data.table or Bioconductor classes. The application still needs its runtime packages to display them.

The legacy version-29 reader remains supported. Opening an old file does not recalculate its results or overwrite the archive. New analysis, download and offline conversion produce schema-1 bundles. SQLite remains the format for the large ClinVar/COSMIC reference databases; it is not required for the panel catalogue itself.

## What is stored

| Field | Contents |
| --- | --- |
| `format`, `schema_version` | `"PanelCat"` and integer `1`. Unsupported schemas are rejected explicitly. |
| `metadata` | Panel, design and analysis IDs; short/full names; original analysis time in UTC; assembly and coordinate convention with certainty flags; calculation/application versions; legacy/new origin. |
| `provenance` | Input row/column selections and original coordinate setting; parent analysis ID; reference manifests; R/package versions and application source checksum for new calculations. Unknown historical information is `NA`, not guessed. |
| `inputs$targets`, `inputs$mask` | Three-column coordinate data frames: character `V1` chromosome, numeric whole-number `V2` start and `V3` end. Stored coordinates are one-based closed GRCh37 intervals. An absent mask is a zero-row table. |
| `sources` | Original target/mask files for UI analyses, or the complete original `.panel` archive for legacy imports. Each attachment records a name, encoding, original SHA-256, stored-byte SHA-256, and compressed/raw bytes. Extra columns and annotations survive here without being expanded in memory. |
| `results$gene_metrics` | One row per gene, with the established 22 metric columns. |
| `results$exon_coverage` | Gene, chromosome, start, end, strand, interval width, covered width before masking, covered width after masking. |
| `results$exon_metadata` | Gene and interval keys, reference exon ID, transcript accession and exon number. New analyses embed this table from the exact RefSeq ranges they used. Several transcript/exon mappings may correspond to one interval. Unavailable transcript annotations are `NA`. |
| `results$mutation_rates` | The four historical COSMIC frequency-sum measures, with their original names. |
| `completeness` | Whether exon details are embedded or require the recorded RefSeq. Gene metrics are embedded; variant details require external databases. |
| `integrity_sha256` | SHA-256 over the serialized bundle excluding this field. Detects accidental changes; it is not a digital signature or proof of authorship. |

Source attachments made by the UI preserve the uploaded bytes, including headers and additional columns. The programmatic analysis API can instead attach an R serialization of the parsed input when no original file was supplied. `encoding` distinguishes those cases. A legacy archive contains the old original-target table and any mask annotations, but cannot recover input bytes that the old application never saved.

Canonical coordinates are neither expanded into annotated rows nor used to infer missing historical coordinate corrections. The design hash sorts and deduplicates interval rows; it does not merge equivalent overlapping/adjacent interval representations. Names and row order do not affect that hash.

## Identity, history and dates

`panel_id` groups successive analyses of a panel. A new independent analysis derives its initial ID from name and design; explicit reanalysis preserves its parent's panel ID. For version 29, the only available grouping key was the panel name, so the adapter uses a documented name-based fallback. Two unrelated legacy panels with the same name can therefore share a family; uploading their distinct analyses still allows comparison in a session. A later naming/curation interface can resolve such cases without altering results.

`design_id` fingerprints the assembly and normalized target/mask rows. `analysis_id` fingerprints the analysis metadata, parameters, references, inputs and results. Names, file paths used for transport and attachment encodings are excluded from analysis identity. `created_at` is the calculation date, not the download/conversion date. Files are named `name_ANALYSIS_ID.panel`.

Exports and repeat imports retain IDs and dates. Loading the same analysis twice is idempotent; different analyses with the same display name receive date/ID suffixes in selectors. The shared catalogue loads the latest embedded analysis date per panel ID; older files remain on disk and can be uploaded separately. Equal-date ties are deterministic by file order, with native bundles preferred over legacy files. Filenames and filesystem modification times are not used to invent analysis dates.

A legacy export can optionally gain embedded exon metadata if its exact named RefSeq is installed. This is a derivative bundle with a new analysis ID and a parent link, the same analysis date and unchanged gene/exon coverage results. Its annotation source checksum is explicitly marked as observed during export, not historically verified. Exporting that enriched bundle again does not create another derivative. If matching metadata is unavailable, export still works and reports the external RefSeq requirement.

Administrative reanalysis produces a new calculation date and analysis ID, retains its panel ID, and records the previous analysis ID as parent. Original snapshots are never overwritten. `UPDATE ALL` uses the stored coordinates and carries forward any legacy uncertainty. Correcting historical BED/mask conventions requires starting a new analysis from verified original files.

## Metric meanings and validation

Prefixes identify `pcb` (RefSeq exon bases), `cmc` (COSMIC variants excluding tier `Other`) and `clv` (ClinVar pathogenic/likely pathogenic variants). The existing UI calls `pcb` “coding bases”; the prepared reference is made with `exonsBy`, so it represents exon spans, including UTR/noncoding annotations present in that source, rather than a CDS-only guarantee. This pass does not redefine the reference content.

| Suffix | Meaning |
| --- | --- |
| `tot` | Total reference bases or distinct gene/variant identifiers for the gene. |
| `covt` | Covered by the targets before applying a mask. |
| `bl` | Coverage removed by masking: `covt - cov`. |
| `cov` | Covered after masking. |
| `ncov` | Not covered by targets before masking: `tot - covt`. |
| `covp`, `covtp` | `100 * cov / tot` and `100 * covt / tot`. |

Calculation version `2.0.0` counts reduced, disjoint exon intervals per gene, joins results by gene rather than position, and records known zero for fully masked/no-mask counts. Variant counts deduplicate gene/variant identifiers, with a variant covered only when its whole interval fits within the target/unmasked ranges. For duplicate records with different COSMIC frequencies, the first row in database rowid order supplies the gene-level frequency. No-reference-variant totals are zero; their coverage percentages are `NA` because a percentage of zero total is undefined. Unknown historical values remain `NA`; the plots no longer convert unknown measurements to zero.

The four `cmcNcovPosRate*` values sum source `COSMIC_SAMPLE_POSRATE` values for uncovered mutations, either among targeted genes or across the database, before/after masking. Global sums retain the source database's row-based weighting; they are not deduplicated cohort probabilities. Their scientific interpretation is unchanged and needs a separate methodological review if used beyond the existing research comparison.

New calculations must satisfy nonnegative integer counts, `cov <= covt <= tot`, `covt = cov + bl`, `tot = covt + ncov`, consistent percentages, and exon coverage bounded by width. Duplicate genes, malformed coordinates, missing fields, unknown schemas, damaged attachments and integrity/identity mismatches are rejected. Numerical inconsistencies in legacy-origin bundles are reported in **Panels** and the audit report, never silently rewritten. New calculations with invalid counts fail instead of being saved.

The inspected December 2023 catalogue contains historical inconsistencies: 324 ClinVar and 284 COSMIC gene/panel rows fail `covt = cov + bl`; 1,200 RefSeq rows have unknown masked counts and five fully masked genes have unknown unmasked coverage. Those results are preserved. Legacy calculation code was not uniquely versioned, so its label is `legacy-29-unidentified`, not the current algorithm version.

## Portability and reference matching

- Gene comparisons work from the bundle alone.
- New bundles and enriched legacy exports support exon tables/graphs without RefSeq installed. Unenriched legacy files need their exact recorded RefSeq filename. The separate old `exdb` is no longer guessed from the newest file.
- ClinVar/COSMIC detail tables need the corresponding external SQLite file. New analyses record SHA-256 hashes and require matching bytes. An otherwise matching prepared file with a different supported timestamp name can be located by hash. A file at the recorded name with the wrong checksum is rejected.
- Legacy files only recorded reference filenames. They can use that exact name, accompanied by a provenance warning; they cannot establish that its contents are historically authentic. Newer references are never substituted silently.
- Detailed variant tables still show all covered reference records; gene summaries apply the pathogenicity/tier filters above, so their row counts need not equal those tables.

Reference release labels are `NA` when not independently known. A filename timestamp is a preparation time, not an upstream release. New analyses also record the R/package versions and SHA-256 of application source files. This is provenance, not a fully locked or automatically restored software environment.

Reference checksums are computed lazily and cached by file path, size, modification and change time. Preparing references clears their data caches. Treat prepared references as immutable files; publish new names and restart workers after externally replacing data. Bundles do not embed licensed COSMIC datasets, and copying references remains subject to their source terms.

## Inspect, convert and extract

Run these commands from the repository root. They do not download data or reanalyse panels:

```bash
Rscript scripts/panel_files.R audit panels > panel-audit.tsv
Rscript scripts/panel_files.R convert panels panels-v1 > panel-conversion.tsv
```

Conversion reads **every** `.panel`, including older analyses, and writes to a separate directory. Existing identical output is reused; conflicting output is rejected. Publication is atomic per file using a temporary file and a non-overwriting hard link on the same filesystem. The filesystem must support hard links. A failed batch may have produced some valid outputs; the report lists errors and the command exits nonzero. Correct the problem and rerun. No input file is replaced.

To embed legacy exon details where matching references exist:

```bash
Rscript scripts/panel_files.R convert panels panels-v1-with-exons . > panel-conversion.tsv
```

This optional step needs the analysis packages and matching RefSeq files. In this repository only the December 2023 reference is present; older snapshots keep their explicit external-reference requirement. Conversion never gives older snapshots newer annotations. Review the report's `exons` and `notes` columns.

Extract an original archive or uploaded file using its attachment key:

```bash
Rscript scripts/panel_files.R extract path/to/example.panel legacy_archive recovered-legacy.panel
Rscript scripts/panel_files.R extract path/to/new-analysis.panel target original-target.bed
Rscript scripts/panel_files.R extract path/to/new-analysis.panel mask original-mask.bed
```

Extraction verifies checksums, decompresses when needed, and refuses an existing destination. For a programmatically attached R table, use an `.rds` destination instead of `.bed`. A normal R session can inspect a bundle using `readRDS()`. To validate before working with it:

```r
source("R/bootstrap.R")
code <- panelcat_load_code()
panel <- code$panelcat_read_panel("path/to/example.panel")
panel$metadata
panel$results$gene_metrics
code$panelcat_panel_warnings(panel)
```

## Deploy a converted catalogue

Conversion is optional. Keeping the repository's original files is the default, with adaptation in memory. For a converted server catalogue, first inspect the conversion/audit reports and keep the original directory as a backup. With the default installation paths and a prepared `panels-v1` directory:

```bash
sudo install -d -m 0750 -o root -g shiny /var/lib/panelcat/panels-next
sudo rsync -a --chown=root:shiny --chmod=D750,F640 panels-v1/ /var/lib/panelcat/panels-next/
sudo Rscript /srv/shiny-server/panelcat/scripts/panel_files.R audit /var/lib/panelcat/panels-next
sudo systemctl stop shiny-server
sudo mv /var/lib/panelcat/panels /var/lib/panelcat/panels-before-schema1
sudo mv /var/lib/panelcat/panels-next /var/lib/panelcat/panels
sudo systemctl start shiny-server
```

Use fresh staging/backup directory names if they already exist. Do not copy reports or unrelated files into the catalogue. Keep backups outside `panels/`, because catalogue discovery reads all `.panel` files there. Rollback consists of stopping the service, moving the converted directory aside, restoring the backup as `panels/`, and starting again. Rerunning the server installer also copies repository panels; matching legacy/native snapshots are deduplicated by family/date, but keeping redundant legacy files adds startup I/O.

## Why RDS, and what remains

The current 13-panel catalogue is small enough to fit comfortably in memory once masks/attachments are separated. A database would add schema migrations, query code, connection handling and export logic without removing the need for portable snapshots. SQLite becomes useful if the app gains a large searchable history, cross-panel filtering without loading results, or durable multi-user writes. It could index the catalogue while preserving `.panel` bundles for exchange.

RDS remains R-specific, requires whole-object reads, and is not a queryable or human-readable interchange format. Original compressed attachments duplicate some normalized data on disk. Checksum validation and legacy adaptation have a startup cost; native bundles avoid expanding the large legacy annotations. There is no digital signature, dependency lockfile, automated scientific revalidation or CDS-only reinterpretation in this migration. Those are separate changes, not promises made by schema 1.
