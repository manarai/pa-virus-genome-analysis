#!/usr/bin/env bash
# Run the same PHAROKKA/PHANOTATE annotation settings used on PA-virus.
set -Eeuo pipefail

if [[ $# -ne 2 ]]; then
  printf 'Usage: %s PHAROKKA_DATABASE_DIR NEW_OUTPUT_DIR\n' "${0##*/}" >&2
  exit 2
fi
root=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd -P)
input="$root/data/reference_Pseudomonas_phage_L15_OQ992559.1.fasta"
db=$1
output=$2
[[ -f "$input" ]] || { echo "ERROR: input FASTA not found: $input" >&2; exit 1; }
[[ -d "$db" ]] || { echo "ERROR: database directory not found: $db" >&2; exit 1; }
[[ ! -e "$output" && ! -L "$output" ]] || { echo "ERROR: output already exists; choose a new path: $output" >&2; exit 1; }
command -v pharokka >/dev/null 2>&1 || { echo 'ERROR: pharokka not on PATH' >&2; exit 1; }
command -v mmseqs >/dev/null 2>&1 || { echo 'ERROR: mmseqs not on PATH' >&2; exit 1; }
pharokka_version=$(pharokka --version 2>&1 || true)
if ! grep -Eq '(^|[^0-9])1\.10\.1([^0-9]|$)' <<<"$pharokka_version"; then
  printf 'ERROR: expected PHAROKKA 1.10.1; observed: %s\n' "$pharokka_version" >&2
  exit 1
fi
mmseqs_version=$(mmseqs version 2>&1 || true)
if ! grep -Eq '(^|[^0-9A-Za-z])18\.8cc5c([^0-9A-Za-z]|$)' <<<"$mmseqs_version"; then
  printf 'ERROR: expected MMseqs2 18.8cc5c; observed: %s\n' "$mmseqs_version" >&2
  exit 1
fi
# Deliberately no force, fast mode, or genome reorientation.
exec pharokka run -i "$input" -d "$db" -o "$output" -t 4 -p L15 -l L15TMP
