#!/usr/bin/env bash
# Download and verify the public Pharokka v1.8.0 database archive.
set -Eeuo pipefail

usage() {
  printf 'Usage: %s OUTPUT_DIR\n' "${0##*/}" >&2
  exit 2
}

[[ $# -eq 1 ]] || usage
outdir=$1
[[ ! -L "$outdir" ]] || { echo "ERROR: output path is a symlink: $outdir" >&2; exit 1; }

command -v python3 >/dev/null 2>&1 || { echo 'ERROR: python3 is required' >&2; exit 1; }
command -v tar >/dev/null 2>&1 || { echo 'ERROR: tar is required' >&2; exit 1; }
command -v sha256sum >/dev/null 2>&1 || { echo 'ERROR: sha256sum is required' >&2; exit 1; }
command -v md5sum >/dev/null 2>&1 || { echo 'ERROR: md5sum is required' >&2; exit 1; }

mkdir -p "$outdir"
archive="$outdir/pharokka_v1.8.0_databases.tar.gz"
target="$outdir/pharokka_v1.8.0_databases"
[[ ! -e "$target" && ! -L "$target" ]] || {
  echo "ERROR: extracted database path already exists; choose a fresh output directory: $target" >&2
  exit 1
}
sha256_expected='d3c1de69c3ee00583fd8c2a3292766d61175403daad4e254376984a5c579df3f'
md5_expected='a63c485241b900a11989bd1821bfbb09'

# Download retries incomplete byte-range chunks and verifies the complete archive.
script_dir=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
python3 "$script_dir/download_database.py" "$outdir"

printf '%s  %s\n' "$sha256_expected" "$archive" | sha256sum --check --strict
printf '%s  %s\n' "$md5_expected" "$archive" | md5sum --check --strict

tar --extract --gzip --file "$archive" --directory "$outdir"
printf 'Verified and extracted Pharokka v1.8.0 databases under %s\n' "$outdir"
