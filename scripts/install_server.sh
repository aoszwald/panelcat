#!/usr/bin/env bash
# Ubuntu 26.04 LTS (including 26.04.1), amd64, systemd.
set -Eeuo pipefail
umask 022

usage() {
  cat <<'HELP'
Usage: sudo bash scripts/install_server.sh [options]

Installs R, CRAN/Bioconductor dependencies and Shiny Server, deploys PanelCat,
and starts it at http://SERVER:3838/panelcat/. Run on the target Ubuntu VM.

  --dry-run          Show the plan without changing the machine or downloading
  --app-dir PATH     Application code (default /srv/shiny-server/panelcat)
  --data-dir PATH    Panels and references (default /var/lib/panelcat)
  --port NUMBER      HTTP port (default 3838)
  --cores NUMBER     Parallel R package builds (default 1)
  --runtime-only     Install comparison UI dependencies only
  --update-packages  Update installed app dependencies and selected OS/R packages
  --reinstall-packages  Rebuild R app packages and their required dependencies
  --replace-config   Back up and replace an existing unmanaged Shiny Server config
  --help             Show this help

Prepared reference files in the repository root are copied if present.
COSMIC source files are never downloaded or copied automatically.
Existing panel/reference files in the data directory are retained.
HELP
}

fail() { printf 'Error: %s\n' "$*" >&2; exit 1; }
script_dir=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
repo_dir=$(cd -- "$script_dir/.." && pwd)
app_dir=/srv/shiny-server/panelcat
data_dir=/var/lib/panelcat
port=3838
cores=1
profile=all
package_mode=missing
dry_run=false
replace_config=false
while (($#)); do
  case "$1" in
    --help) usage; exit 0 ;;
    --dry-run) dry_run=true; shift ;;
    --runtime-only) profile=runtime; shift ;;
    --replace-config) replace_config=true; shift ;;
    --update-packages|--reinstall-packages)
      [[ $package_mode == missing ]] || fail "Choose either --update-packages or --reinstall-packages"
      if [[ $1 == --update-packages ]]; then package_mode=update; else package_mode=reinstall; fi
      shift ;;
    --app-dir|--data-dir|--port|--cores)
      (($# >= 2)) || fail "$1 needs a value"
      case "$1" in
        --app-dir) app_dir=$2 ;;
        --data-dir) data_dir=$2 ;;
        --port) port=$2 ;;
        --cores) cores=$2 ;;
      esac
      shift 2 ;;
    *) fail "Unknown argument: $1" ;;
  esac
done

[[ $port =~ ^[0-9]{1,5}$ ]] && ((10#$port >= 1 && 10#$port <= 65535)) || fail "Invalid port"
[[ $cores =~ ^[1-9][0-9]{0,2}$ ]] || fail "Invalid build core count"
port=$((10#$port))
for path in "$app_dir" "$data_dir"; do
  [[ $path =~ ^/[A-Za-z0-9_./-]+$ && $path != / && $path != *..* ]] || fail "Use an absolute directory without spaces or '..': $path"
done
app_dir=$(realpath -m -- "$app_dir")
data_dir=$(realpath -m -- "$data_dir")
[[ $app_dir != "$data_dir" && $data_dir != "$app_dir/"* && $app_dir != "$data_dir/"* ]] || fail "Application and data directories must be separate"
[[ $app_dir != "$repo_dir" && $app_dir != "$repo_dir/"* ]] || fail "Deploy to a directory outside this checkout"
[[ -f $repo_dir/app.R && -d $repo_dir/R && -d $repo_dir/panels ]] || fail "Run from a complete PanelCat checkout"

cat <<PLAN
Target: Ubuntu 26.04 LTS / amd64
Source: $repo_dir
Application: $app_dir
Data: $data_dir
R dependencies: $profile (up to $cores build jobs), mode: $package_mode
Existing working packages are retained unless updates/reinstallation are requested.
Shiny Server: 1.5.24.1047, HTTP port $port, path /panelcat/
Will install OS packages and R, copy code/panels/prepared references,
write a managed Shiny Server configuration, and restart shiny-server.
Reference downloads/preparation require a separate explicit maintenance step.
PLAN
$dry_run && exit 0

((EUID == 0)) || fail "Run this installer with sudo on the target VM"
# shellcheck source=/dev/null
source /etc/os-release
[[ ${ID:-} == ubuntu && ${VERSION_ID:-} == 26.04* ]] || fail "This installer targets Ubuntu 26.04 LTS (including 26.04.1)"
[[ $(dpkg --print-architecture) == amd64 ]] || fail "Posit's Shiny Server binary requires amd64; use an x86-64 VM"
[[ -d /run/systemd/system ]] || fail "A booted systemd VM is required"
config=/etc/shiny-server/shiny-server.conf
if [[ -f $config ]] && ! grep -q '^# Managed by PanelCat installer$' "$config" && ! $replace_config; then
  fail "An existing Shiny Server configuration was found. Review it, then use --replace-config to back it up and replace it."
fi

export DEBIAN_FRONTEND=noninteractive
apt_options=(-y --no-install-recommends)
[[ $package_mode == update ]] || apt_options+=(--no-upgrade)
apt-get update
# fs now links against system libuv; missing headers break Shiny and testthat transitively.
apt-get install "${apt_options[@]}" ca-certificates curl gnupg rsync build-essential gfortran \
  pkg-config libuv1-dev cmake autoconf automake libtool libcurl4-openssl-dev libssl-dev libxml2-dev libsqlite3-dev libicu-dev \
  zlib1g-dev libbz2-dev liblzma-dev libpng-dev libjpeg-dev libtiff-dev \
  libfontconfig1-dev libfreetype6-dev libharfbuzz-dev libfribidi-dev \
  libgit2-dev libglpk-dev libgsl-dev libudunits2-dev libzstd-dev libdeflate-dev

temp_dir=$(mktemp -d)
trap 'rm -rf -- "$temp_dir"' EXIT
install -d -m 0755 /etc/apt/keyrings
curl --fail --location --retry 3 https://cloud.r-project.org/bin/linux/ubuntu/marutter_pubkey.asc -o "$temp_dir/cran.asc"
gpg --batch --yes --dearmor -o /etc/apt/keyrings/panelcat-cran.gpg "$temp_dir/cran.asc"
chmod 0644 /etc/apt/keyrings/panelcat-cran.gpg
printf '%s\n' 'deb [arch=amd64 signed-by=/etc/apt/keyrings/panelcat-cran.gpg] https://cloud.r-project.org/bin/linux/ubuntu resolute-cran40/' \
  > /etc/apt/sources.list.d/panelcat-cran.list
apt-get update
apt-get install "${apt_options[@]}" r-base r-base-dev
pkg-config --exists libuv || fail "libuv development files are not visible to pkg-config"

# Use the system site library, not root's private library, so shiny can load it.
install -d -m 0755 /usr/local/lib/R/site-library
r_options=()
[[ $package_mode == missing ]] || r_options+=("--$package_mode")
R_LIBS_USER=/usr/local/lib/R/site-library PANELCAT_INSTALL_CORES="$cores" \
  PANELCAT_INSTALL_LOG_DIR=/var/log/panelcat-install \
  Rscript "$repo_dir/scripts/install_dependencies.R" "$profile" "${r_options[@]}"

# Posit's documented Ubuntu binary is also used on newer Ubuntu LTS releases.
# https://docs.posit.co/shiny-server/#installation
shiny_version=$(dpkg-query -W -f='${Version}' shiny-server 2>/dev/null || true)
shiny_status=$(dpkg-query -W -f='${Status}' shiny-server 2>/dev/null || true)
if [[ $shiny_status != 'install ok installed' ]] || { [[ $package_mode == update ]] && dpkg --compare-versions "$shiny_version" lt 1.5.24.1047; }; then
  curl --fail --location --retry 3 \
    https://download3.rstudio.org/ubuntu-20.04/x86_64/shiny-server-1.5.24.1047-amd64.deb \
    -o "$temp_dir/shiny-server.deb"
  chmod 0755 "$temp_dir"
  chmod 0644 "$temp_dir/shiny-server.deb"
  apt-get install -y "$temp_dir/shiny-server.deb"
else
  printf 'Keeping installed Shiny Server %s\n' "$shiny_version"
fi
id shiny >/dev/null

install -d -m 0755 "$app_dir" "$app_dir/scripts"
install -d -m 0750 -o root -g shiny "$data_dir" "$data_dir/panels" "$data_dir/db_ori"
# Explicit allowlist: do not deploy .git, local history, licensed raw data, or app_full.R.
rsync -a --chown=root:root --chmod=D755,F644 "$repo_dir/R" "$repo_dir/docs" "$app_dir/"
install -m 0644 "$repo_dir/app.R" "$repo_dir/cats.png" "$repo_dir/LICENSE.md" "$repo_dir/README.md" "$app_dir/"
install -m 0644 "$repo_dir/scripts/prepare_references.R" "$repo_dir/scripts/install_dependencies.R" "$repo_dir/scripts/panel_files.R" "$app_dir/scripts/"
rsync -a --chown=root:shiny --chmod=D750,F640 --include='*.panel' --exclude='*' "$repo_dir/panels/" "$data_dir/panels/"
shopt -s nullglob
for file in "$repo_dir"/txdb_*.rds "$repo_dir"/exdb_*.rds "$repo_dir"/clvmd5_*.rds \
            "$repo_dir"/sqldb_clinvar_* "$repo_dir"/sqldb_cosmic_*; do
  [[ -f $file ]] || continue
  install -m 0640 -o root -g shiny "$file" "$data_dir/"
done
printf 'PANELCAT_DATA_DIR=%s\n' "$data_dir" > "$app_dir/.Renviron"
chmod 0644 "$app_dir/.Renviron"

# Check package visibility and construct the app as its actual service user.
runuser -u shiny -- env PANELCAT_DATA_DIR="$data_dir" Rscript -e \
  'args <- commandArgs(TRUE); setwd(args[1]); stopifnot(inherits(source("app.R")$value, "shiny.appobj"))' "$app_dir"

install -d -m 0755 /etc/shiny-server
install -d -m 0750 -o shiny -g shiny /var/log/shiny-server/panelcat
if [[ -f $config ]]; then
  backup=$(mktemp "${config}.backup.XXXXXXXX")
  cp -p -- "$config" "$backup"
  printf 'Previous configuration saved to %s\n' "$backup"
fi
cat > "$config" <<CONFIG
# Managed by PanelCat installer
run_as shiny;
server {
  listen $port;
  location /panelcat {
    app_dir $app_dir;
    log_dir /var/log/shiny-server/panelcat;
    directory_index off;
    app_init_timeout 120;
    app_idle_timeout 0;
  }
}
CONFIG
systemctl enable shiny-server
systemctl restart shiny-server
systemctl is-active --quiet shiny-server
# Retrying HTTP detects bad configuration/startup errors instead of claiming success.
for attempt in {1..15}; do
  if curl --fail --silent --max-time 10 "http://127.0.0.1:$port/panelcat/" -o /dev/null; then
    printf '\nPanelCat is ready at http://SERVER:%s/panelcat/\n' "$port"
    printf 'Allow TCP %s in your VM/provider firewall, or use your existing reverse proxy.\n' "$port"
    exit 0
  fi
  sleep 2
done
fail "HTTP startup check failed. Inspect journalctl -u shiny-server and /var/log/shiny-server/panelcat"
