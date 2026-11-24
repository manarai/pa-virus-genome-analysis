# PA-virus vs. L15: local BLASTN alignment methods

## Reference and data

The sole comparison subject is the public [NCBI Nucleotide record OQ992559.1, *Pseudomonas* phage L15, complete genome](https://www.ncbi.nlm.nih.gov/nuccore/OQ992559.1). Its 71,977-bp GenBank LOCUS is annotated **linear**. The original public-record retrieval used NCBI EFetch, with only accession `OQ992559` sent in either request:

```text
https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=OQ992559&rettype=fasta&retmode=text
https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=OQ992559&rettype=gbwithparts&retmode=text
```

Saved response headers record 2026-11-24 21:11:05 UTC for the FASTA and 21:11:06 UTC for GenBank. `data/reference_Pseudomonas_phage_L15_OQ992559.1.fasta` and `.gbk` are byte-for-byte copies of those records. The reference FASTA sequence and GenBank ORIGIN agree; their common uppercase, unwrapped sequence SHA-256 is `d94f7a4448ca1d8a3c4ab4b04cdc4416dccd59f2b11d8851f549e448de451bea`. Retrieval and original software metadata are in `provenance/PAvirus_vs_L15_versions_and_retrieval.txt`; the preserved HTTP headers redact session identifiers and cookies.

The query is the local `data/PA_virus_provisional.fasta`, a 71,984-nt unpublished sequence. The local workflow has no retrieval or other network step. The query, extended table with gapped query-derived sequence, and derived alignment and summary files should be kept private. They may be stored in the user-authorized private project repository; do not send them to public services or disclose them more broadly without authorization from the research team.

## Exact alignment and verification

The original search used `blastn: 2.12.0+` (Debian package `2.12.0+ds-4build2`, build Apr 1 2024), Python 3.12.3, and the explicitly set parameters shown below; other BLAST settings were defaults. DUST and soft masking were disabled. The search used a single local subject, not a remote database. This is the exact BLAST command and the 12-column projection, with paths expressed portably from the repository root:

```bash
Q="$PWD/data/PA_virus_provisional.fasta"
S="$PWD/data/reference_Pseudomonas_phage_L15_OQ992559.1.fasta"
D="$PWD/work/l15_alignment"
mkdir -p "$D"
blastn -task blastn -query "$Q" -subject "$S" \
  -evalue 1e-5 -dust no -soft_masking false \
  -outfmt '6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore nident gaps qlen slen sstrand btop qseq sseq' \
  -out "$D/blastn.extended.tsv"
cut -f1-12 "$D/blastn.extended.tsv" > "$D/blastn.outfmt6.tsv"
python3 workflow/validate_l15_alignment.py "$D" > "$D/analysis.log"
```

Alternatively, from any working directory, call `workflow/run_l15_blastn.sh` by path, optionally passing an output directory, then call `workflow/validate_l15_alignment.py` with the same directory. The runner requires `blastn` 2.12.0+ on `PATH`, refuses a different version, defaults to the repository's ignored `work/l15_alignment`, and replaces the two BLAST output files there. Relative output directories are relative to the caller's current directory. For example, from the repository root:

```bash
./workflow/run_l15_blastn.sh work/l15_alignment
python3 workflow/validate_l15_alignment.py work/l15_alignment > work/l15_alignment/analysis.log
```

The validator also accepts `--query`, `--reference-fasta`, and `--reference-gbk` paths. It verifies accession/version and FASTA/GenBank sequence equality, source segments and the gapped alignment/BTOP, identity, mismatches, gaps and strand; if the 12-column file is present, it verifies that it equals the first 12 extended columns. It reports the observed HSP count and recomputes coverage, writing `alignment_summary.json` and `figure_alignment_blocks.tsv` into the specified alignment directory. The runner does not automatically refresh those validation files, so rerun the validator after each search. The saved `analysis/PAvirus_vs_L15_blastn.tsv` is the original headerless 12-column output for the plot, and `analysis/PAvirus_vs_L15_blastn_extended.tsv` preserves the original 20-column raw output including aligned sequences. The reproduced alignment summary and blocks are also saved in `analysis/`; the three input paths in the saved summary have been converted to repository-relative paths.

## Results and interpretation

The original alignment has two plus-strand local high-scoring segment pairs (HSPs). Coordinates are 1-based, inclusive; identity is per HSP, with gap columns included in the denominator.

| HSP | Query start–end | L15 start–end | Alignment columns | Identity | Mismatches | Gap openings | E-value | Bit score |
|---|---|---|---:|---:|---:|---:|---:|---:|
| 1 | 1–59,118 | 12,868–71,977 | 59,133 | 98.637% | 768 | 15 | 0.0 | 1.030e+05 |
| 2 | 59,118–71,984 | 1–12,867 | 12,867 | 97.365% | 339 | 0 | 0.0 | 21,676 |

The `0.0` E-values are BLAST's numerical display/underflow for very small values, not exact zero probabilities; they are specific to the single-subject search. HSP 1 contains 58,327 identical columns and 38 gap bases; HSP 2 contains 12,528 identical columns and no gaps.

Reference spans are adjacent and query spans overlap at **query base 59,118**. This shared G maps to reference base 71,977 (G) in HSP 1 and reference base 1 (G) in HSP 2; it is not a unique one-to-one endpoint mapping. The union of HSP spans covers all 71,984 query and 71,977 reference positions, counting the overlap once. Span coverage includes bases opposite gaps: after deduplication, nucleotide-to-nucleotide pairs cover 71,961 query bases (99.9680%) and 71,962 reference bases (99.9792%). The combined HSP-column-weighted identity is 70,855/72,000 = 98.4097%, counting the overlapping query position twice; it is not whole-genome ANI or a non-overlapping global-alignment identity.

The ribbons depict **HSP boundary spans**, not base-by-base connections or a global alignment. The block order is consistent with an **apparent coordinate-origin shift**, but does not establish biological topology or circularity, particularly since the public record is annotated linear. Neither the ribbons nor these two local alignments establish whole-genome ANI.
