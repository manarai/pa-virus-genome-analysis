#!/usr/bin/env bash
# Reproduce the successful Pharokka run without overwriting prior output.
set -Eeuo pipefail

usage() {
  printf 'Usage: %s INPUT_FASTA DATABASE_DIR OUTPUT_DIR\n' "${0##*/}" >&2
  exit 2
}

[[ $# -eq 3 ]] || usage
input_fasta=$1
database_dir=$2
output_dir=$3

[[ -f "$input_fasta" ]] || { echo "ERROR: input FASTA is not a regular file: $input_fasta" >&2; exit 1; }
[[ -d "$database_dir" ]] || { echo "ERROR: database directory does not exist: $database_dir" >&2; exit 1; }
[[ ! -e "$output_dir" && ! -L "$output_dir" ]] || { echo "ERROR: output already exists; choose a fresh directory: $output_dir" >&2; exit 1; }

command -v pharokka >/dev/null 2>&1 || { echo 'ERROR: pharokka is not on PATH' >&2; exit 1; }
command -v mmseqs >/dev/null 2>&1 || { echo 'ERROR: mmseqs is not on PATH' >&2; exit 1; }

pharokka_version=$(pharokka --version 2>&1 || true)
if ! grep -Eq '(^|[^0-9])1\.10\.1([^0-9]|$)' <<<"$pharokka_version"; then
  printf 'ERROR: expected Pharokka v1.10.1; observed:\n%s\n' "$pharokka_version" >&2
  exit 1
fi
mmseqs_version=$(mmseqs version 2>&1 || true)
if ! grep -Eq '(^|[^0-9A-Za-z])18\.8cc5c([^0-9A-Za-z]|$)' <<<"$mmseqs_version"; then
  printf 'ERROR: expected MMseqs2 v18.8cc5c; observed:\n%s\n' "$mmseqs_version" >&2
  exit 1
fi

# Deliberately no -f/--force, no --fast, and no reorientation option.
exec pharokka run \
  -i "$input_fasta" \
  -d "$database_dir" \
  -o "$output_dir" \
  -t 4 \
  -p PAvirus \
  -l PAVTMP
