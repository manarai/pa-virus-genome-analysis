#!/usr/bin/env bash
# Reproduce the L15 comparison entirely locally, using the saved reference.
set -euo pipefail
umask 077

usage() {
    cat <<'EOF'
Usage: workflow/run_l15_blastn.sh [OUTPUT_DIR]

Run the original local BLASTN 2.12.0+ search. OUTPUT_DIR defaults to the
repository's ignored work/l15_alignment directory. A relative OUTPUT_DIR is
relative to the caller's current directory. Existing output files are replaced.
No sequence is sent to any remote service.
EOF
}

if [[ ${1:-} == -h || ${1:-} == --help ]]; then
    usage
    exit 0
fi
if (( $# > 1 )); then
    usage >&2
    exit 2
fi

ROOT=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd -P)
QUERY="$ROOT/data/PA_virus_provisional.fasta"
SUBJECT="$ROOT/data/reference_Pseudomonas_phage_L15_OQ992559.1.fasta"
OUT_DIR=${1:-"$ROOT/work/l15_alignment"}

for input in "$QUERY" "$SUBJECT"; do
    if [[ ! -f $input || ! -r $input ]]; then
        printf 'Cannot read input: %s\n' "$input" >&2
        exit 1
    fi
done
if ! command -v blastn >/dev/null 2>&1; then
    printf '%s\n' 'Error: blastn 2.12.0+ is required on PATH.' >&2
    exit 1
fi
blast_version=$(blastn -version)
if [[ ${blast_version%%$'\n'*} != 'blastn: 2.12.0+' ]]; then
    printf 'Error: expected blastn 2.12.0+; got %s\n' "${blast_version%%$'\n'*}" >&2
    exit 1
fi
mkdir -p -- "$OUT_DIR"
OUT_DIR=$(cd -- "$OUT_DIR" && pwd -P)
tmp=$(mktemp -d "$OUT_DIR/.l15_blastn.XXXXXXXX")
trap 'rm -rf -- "$tmp"' EXIT

blastn -task blastn -query "$QUERY" -subject "$SUBJECT" \
    -evalue 1e-5 -dust no -soft_masking false \
    -outfmt '6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore nident gaps qlen slen sstrand btop qseq sseq' \
    -out "$tmp/blastn.extended.tsv"
cut -f1-12 "$tmp/blastn.extended.tsv" > "$tmp/blastn.outfmt6.tsv"
mv -f -- "$tmp/blastn.extended.tsv" "$OUT_DIR/blastn.extended.tsv"
mv -f -- "$tmp/blastn.outfmt6.tsv" "$OUT_DIR/blastn.outfmt6.tsv"
printf 'Local BLAST outputs written to %s\n' "$OUT_DIR"
printf 'Validate with: python3 "%s/workflow/validate_l15_alignment.py" "%s"\n' "$ROOT" "$OUT_DIR"
