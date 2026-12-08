# PanelCat

Compare NGS panel target regions and coverage against GRCh37 reference annotations.

- [Run locally](#run-locally)
- [Install on Ubuntu 26.04.1](#install-on-ubuntu-26041)
- [Reference databases](#reference-databases)
- [New panel analysis](#new-panel-analysis)
- [Development](#development)

## Disclaimer
- PanelCAT uses specifications of NGS panels (target region files) and public scientific databases (RefSeq, ClinVar, COSMIC) to visualise and compare target regions of NGS Panels. PanelCAT is intended to inform researchers on panel target regions by providing a visualisation of existing data, and to assist in researchers' choice of NGS panels for experimental purposes. The results of PanelCAT are not suggestions for any specific product or manufacturer. The results of this software are for informational use only, research use only, and come with absolutely no guarantee of any form. The results provided by PanelCAT are highly dependent on the input, and on external databases, which are not controlled by PanelCAT.
- The results of this software are NOT intended for medical purposes, e.g., medical advice, diagnosis, prevention, or treatment decisions. As such, this software is NOT intended to assist in a medical setting in determining, e.g., physiological and pathological states, congenital conditions or predisposition, recipient safety or compatibility, treatment response or interactions, or in monitoring therapeutic measures.
- Medical tests may only performed by certified and authorised professionals, using devices in accordance with EU 745/2017 (MDR) or EU 746/2017 (IVDR). This software is intended for research-use only and does NOT constitute a medical device according to EU 745/2017 (MDR), and does NOT constitute an in-vitro diagnostic medial device, or an accessory for an in vitro diagnostic medical device, according to EU 746/2017 (IVDR)
## Introduction
- NGS panels are widely used many areas of biological research. However, correct interpretation of variant calls often requires detailed understanding of the panel target regions. For instance, you may need to know precisely what portion of genes (and more specifically, which exons, or known mutations) are targeted by specific panels. It is useful to directly compare between panels that are available at your lab. PanelCAT (online available at http://panelcat.net) is an open-source tool to analyse, visualise and compare NGS panel target regions. PanelCAT uses R and ShinyR, and is provided per AGPL-3 license. PanelCat is NOT a clinically validated tool and designed for RESEARCH USE ONLY.
- Regarding BED file format and zero-based indexed coordinates, see https://en.wikipedia.org/wiki/BED_(file_format)#Coordinate_system.
## Run locally

Install R (4.4 or newer; development checks use 4.5.3), then run these commands from the repository root:

```bash
Rscript scripts/install_dependencies.R all
Rscript -e 'shiny::runApp(".")'
```

The same R scripts work on Windows after installing R and the matching Rtools if packages need compilation. RStudio is optional. In RStudio, open the repository as a project and run `source("panelcat_packages.R")` once, then use **Run App** on `app.R`.

Package installation is explicit: neither app entry point installs packages, downloads databases, or starts an update during startup. The supplied `.panel` files are enough to compare gene metrics. New bundles also include exon/transcript details. Legacy exon views and variant tables require the exact references recorded by the panel; new analyses require prepared references.

For a smaller comparison-only installation, use `Rscript scripts/install_dependencies.R runtime`. Install `all` later to enable analysis and reference maintenance.

## Install on Ubuntu 26.04.1

On a fresh **Ubuntu 26.04 LTS / 26.04.1 amd64 (x86-64) VM**, download or clone this repository, enter its directory, and run:

```bash
bash scripts/install_server.sh --dry-run
sudo bash scripts/install_server.sh
```

The installer installs the system build libraries, R from CRAN's Ubuntu repository, the CRAN/Bioconductor packages, and Shiny Server. It deploys the public app to `/srv/shiny-server/panelcat`, keeps panels and references in `/var/lib/panelcat`, and starts the `shiny-server` systemd service. The app is then available at `http://SERVER:3838/panelcat/`. Allow TCP port 3838 in your VM/provider firewall, or use your existing reverse proxy.

The installer uses the [CRAN Ubuntu instructions](https://cran.r-project.org/bin/linux/ubuntu/) and [Posit's Shiny Server installation instructions](https://docs.posit.co/shiny-server/#installation). Posit's binary requires x86-64; an ARM VM is not supported by this installer.

Options:

```bash
sudo bash scripts/install_server.sh --cores 2 --port 3838
sudo bash scripts/install_server.sh --runtime-only
bash scripts/install_server.sh --help
```

The default installs all dependencies, including maintenance tools and the small test suite. Compilation defaults to one job for small VMs; `--cores` can raise the limit. Compiling Bioconductor dependencies can take a substantial amount of time and memory. The application opens much faster than the one-time installation.

Only application code, `.panel` files, and prepared reference files are deployed. Git metadata, local history, raw COSMIC exports and the maintenance entry point are excluded. Application code and stored data are owned by root; the Shiny service can read them, while uploads and new analyses remain private to the browser session. They are downloadable but are not written into the shared catalogue.

Rerunning the installer refreshes deployed code and copies supplied data without deleting older panel/reference files. Installed, loadable R packages and their required dependencies are skipped. Missing/broken packages and versions below a required minimum are installed or repaired; unrelated packages are not updated. Installed OS packages are kept by default (`apt --no-upgrade`, although satisfying a new dependency may require related package changes). An installed Shiny Server is reused without downloading its `.deb` again.

```bash
# Resume after an interrupted/failed installation; working packages are skipped:
sudo bash scripts/install_server.sh --cores 1
# Explicitly update app R dependencies and the selected OS/R packages:
sudo bash scripts/install_server.sh --update-packages
# Explicitly rebuild app R packages and their required dependency closure:
sudo bash scripts/install_server.sh --reinstall-packages
# Check local R dependencies without installing or consulting repositories:
Rscript scripts/install_dependencies.R all --check
```

The R-only installer also accepts `--update` and `--reinstall`. These options are mutually exclusive. Build logs and a final package-load report are kept under `/var/log/panelcat-install/` by the server installer, or `install-logs/` for the local R script. Set `PANELCAT_INSTALL_LOG_DIR` to change the latter. Package checks run in a fresh R process so a stale loaded namespace cannot hide a failed installation.

If installation fails with **“Package libuv was not found”**, the missing system package is `libuv1-dev`; the updated installer includes it and checks `pkg-config --exists libuv` before installing R packages. This is required by the current [fs package build configuration](https://raw.githubusercontent.com/r-lib/fs/main/configure), a dependency used by Shiny and testthat. For an existing failed VM, `sudo apt-get install -y libuv1-dev` followed by rerunning the installer resumes the work.

Run the installer directly in a terminal. On Ubuntu 26.04, avoid wrapping `sudo` in a `tee` pipeline: sudo-rs job-control issues can leave `apt-get` stopped at a libc trigger. If that happens, inspect process state from a second SSH session before starting another package manager.

The installer backs up the Shiny Server configuration before replacing it. If an existing configuration was not created by this installer, it stops before changing the machine; `--replace-config` explicitly allows replacement after you have reviewed the existing configuration. Existing users are disconnected when the service restarts.

Shiny Server keeps the R worker alive after its first request (`app_idle_timeout 0`) to avoid repeated cold starts. Logs are in `/var/log/shiny-server/panelcat` and `journalctl -u shiny-server`.

The script performs a service-user application check and an HTTP check on the target VM. It has been syntax checked and exercised in dry-run mode during development; a complete installation on a fresh Ubuntu 26.04.1 VM still needs to be verified.

## Reference databases

Existing prepared reference files retain their names and formats:

- `txdb_YYYYMMDD_HHMMSS.rds`: RefSeq exon ranges.
- `exdb_YYYYMMDD_HHMMSS.rds`: exon metadata.
- `sqldb_clinvar_YYYYMMDD_HHMMSS`: ClinVar SQLite database.
- `sqldb_cosmic_YYYYMMDD_HHMMSS`: COSMIC SQLite database.
- `clvmd5_YYYYMMDD_HHMMSS.rds`: checksum of the prepared ClinVar download.

They are not included in Git. If they exist in the checkout used for installation, the installer copies them. You can also copy prepared files into `/var/lib/panelcat` later and restart `shiny-server`. Ensure the `shiny` user can read them.

To prepare them locally, first obtain a licensed **GRCh37 COSMIC Cancer Mutation Census** TSV from the [COSMIC download service](https://cancer.sanger.ac.uk/cosmic/download) and place `cmc_export.tsv` (or `cmc_export_v98.tsv`, etc.) in `db_ori/`. COSMIC registration and licensing must be handled separately; the installer does not acquire or redistribute that data.

```bash
Rscript scripts/prepare_references.R
# Explicitly check/rebuild references later:
Rscript scripts/prepare_references.R --force
```

RefSeq and ClinVar are downloaded only by these commands or explicit maintenance actions. COSMIC symbol matching uses HGNChelper's packaged mapping instead of loading Seurat and making one web request per symbol. Ambiguous/unmapped symbols are retained. Updated analyses may therefore differ from historical analyses; existing saved panels are never silently recomputed.

To prepare references on the deployed server:

```bash
sudo install -m 0640 -o root -g shiny /path/to/cmc_export.tsv /var/lib/panelcat/db_ori/
sudo env PANELCAT_DATA_DIR=/var/lib/panelcat Rscript /srv/shiny-server/panelcat/scripts/prepare_references.R
sudo systemctl restart shiny-server
```

Use `PANELCAT_COSMIC_FILE=/absolute/path/to/export.tsv` if multiple source exports are present. `PANELCAT_DATA_DIR` can point either entry point at a separate data directory; it must contain `panels/`, optional `db_ori/`, and the prepared reference files. The directory must exist. Reference caches are read lazily and shared across sessions in a worker; restart after replacing files externally or publishing new panels.

For local maintenance with a UI:

```bash
Rscript -e 'shiny::runApp("app_full.R")'
```

This uses the same application as `app.R`, with persistent saving and **UPDATE ALL** enabled. Keep it local. Updates create new analysis snapshots, retain their parent IDs, and refresh the current session. Existing snapshots are retained. A public deployment always runs `app.R`, whose server does not register the update handler.

## New panel analysis

Use GRCh37/hg19 target regions. Upload a tab-separated BED/text file with chromosome, start, end columns. Chromosomes need the `chr` prefix. Extra columns are allowed; specify the desired column order when needed. For files with header/metadata lines, specify the first data row (or `start,end`). Invalid rows, columns and coordinates produce an error before analysis starts.

The **Zero-Indexed** checkbox applies to both the target and mask file: BED start coordinates are converted to one-based inclusive starts once, while end coordinates stay unchanged. Choose a panel abbreviation and optionally a full name. After analysis, download the `.panel` result if you want to keep it. Uploading a processed panel adds it only to your session, even in maintenance mode; new analyses in `app_full.R` are saved to the catalogue.

New exports use the **schema-1 `.panel` bundle**, a single compressed RDS file. It records stable panel/design/analysis IDs, the analysis date, input coordinates, original-file attachments, gene results, exon annotations, calculation version and reference SHA-256 checksums. Downloading and reuploading a bundle preserves its identity and date. Distinct analyses with the same name can coexist in a session.

The **Panels** tab provides a download button and provenance/data quality notes. The public app never publishes uploads to the shared catalogue. The catalogue selects the latest embedded analysis date per panel ID; filenames and download dates do not determine recency.

Legacy version-29 panels are imported automatically without changing their saved results. Their original archive is retained as an attachment, including additional target/mask annotations. Missing historical checksums, uncertain coordinate conventions and inconsistent historical counts are reported. Export can embed legacy exon details when the exact named RefSeq file is available; this creates a linked derivative without recalculating metrics. Variant databases are not embedded. A checksum mismatch or missing recorded reference prevents that detail view instead of substituting newer data.

Old processed masks may reflect historical coordinate handling. Re-analysis from the original BED inputs is needed to apply the corrected zero-based conversion; **UPDATE ALL** reuses stored normalised coordinates and preserves the historical uncertainty. It does not repair input conventions.

For format details, metric definitions, portability limits and migration steps, see [the panel format and migration guide](docs/panel-format.md). Optional offline tools:

```bash
# Audit all snapshots, including historical versions:
Rscript scripts/panel_files.R audit panels
# Convert into a separate directory; no recalculation or source overwrite:
Rscript scripts/panel_files.R convert panels panels-v1
# Also embed legacy exon metadata when matching references exist in this checkout:
Rscript scripts/panel_files.R convert panels panels-v1-with-exons .
```

Conversion is optional: the app reads both formats. Keep originals as your archive. For a converted deployment, install first, then replace the deployed `panels/` directory with a reviewed converted catalogue as described in the guide. Prepared reference files remain in their current formats. SQLite storage for the panel catalogue is deferred; the present workload does not justify losing the simple one-file exchange workflow.

## Development

```bash
Rscript tests/run_tests.R
Rscript scripts/benchmark_startup.R
bash -n scripts/install_server.sh
bash scripts/install_server.sh --dry-run
```

The tests use bundled panels and tiny temporary reference fixtures; they do not download data or modify the real catalogue. See [the review and validation notes](docs/code-review.md) for findings, measurements and remaining work.

`app.R` and `app_full.R` are thin entry points. `R/bootstrap.R` wires together the dependency list, panel catalogue, lazy reference store, UI, server output groups, analysis function and maintenance tools. UI comparisons do not require loading Bioconductor. New analysis and UPDATE ALL share `R/analysis.R`. `R/panel_format.R` defines the portable schema, validation and legacy adapter; `R/panels.R` handles catalogue selection and atomic publication. Stored tables use base R data frames, so reading a bundle does not require Bioconductor.
