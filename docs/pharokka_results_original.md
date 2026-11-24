# PA virus: preliminary PHAROKKA annotation

**Run completed:** November 24, 2026 · **Status:** automated preliminary annotation; not ready for GenBank submission.

PHAROKKA completed locally on the 71,984-base sequence extracted from Ruhul's Word document. The sequence in the generated GenBank-format file matches the input FASTA exactly. No genome sequence was uploaded to a web service. The input, coordinates, biological identity and assembly have not been independently validated.

## Results

- **99 predicted protein-coding sequences (CDSs):** 73 assigned to the PHROG “unknown function” category and 26 assigned to other functional categories. Predicted functions include DNA/RNA metabolism, head and packaging, lysis, and tail proteins. These are computational predictions, not experimental confirmation.
- **No tRNAs, tmRNAs or CRISPR arrays were detected** by the tools and settings used. This is a negative computational result, not proof of absence.
- **No hits met this run's CARD or VFDB search criteria.** This does not establish the absence of resistance or virulence genes and does not establish safety.
- **PHROG flagged a separate candidate as “toxin”:** `PAVTMP_CDS_0063`, positions **40,460–40,750**, minus strand, PHROG 6271. Both PHROG search methods found that family. This is a predicted label, not proof of toxin activity. It needs independent homology and biological review, especially if a therapeutic application is being considered. The zero-hit CARD/VFDB result does not negate this PHROG finding.
- The closest match reported by PHAROKKA's Mash search of its August 2025 INPHARED reference sketch was **Pseudomonas phage L15**, accession **OQ992559**, with Mash distance **0.00997914** and **682/1000 shared sketch hashes**. This suggests a close relative worth comparing by whole-genome alignment. Mash distance is not percent nucleotide identity. This reference match alone does not establish the PA isolate's host, species, classification or novelty.

## Important checks before submission

1. **The sequence and topology are not yet verified.** The generated `.gbk` file labels the molecule `linear`, but the input did not establish topology. Do not treat the software's field as evidence that the phage is linear or complete. Verify genome ends, joins, original reads and Eurofins gap-fill evidence.
2. **A predicted CDS at the sequence boundary needs review.** `PAVTMP_CDS_0001`, coordinates 2–100 on the minus strand, has no terminal stop codon in the supplied sequence. Check the assembly ends and whether this feature is incomplete, wraps around an experimentally supported junction, or should be revised. Its original feature-table entry is not marked partial.
3. **Eight alternative-start translations need review.** The GenBank-format protein translations for `PAVTMP_CDS_0045`, `_0062`, `_0077`, `_0079`, `_0080`, `_0085`, `_0089`, and `_0091` begin with V or L from a predicted GTG or TTG start. If those are confirmed initiation codons under the run's translation table 11, the translated protein normally begins with initiator methionine. Verify each start and the translation before submission. The files here preserve the original PHAROKKA output and have not been corrected.
4. **The highlighted gap-fill regions still need experimental evidence.** Of the four green-highlighted document intervals, 45,830–45,946 overlaps `PAVTMP_CDS_0082` (a hypothetical protein). The intervals 43,796–43,880, 44,475–44,576 and 71,958–71,984 do not overlap any CDS predicted in this run. These are 1-based inclusive coordinates for the sequence in this package, and will change if it is reoriented or edited.
5. **Curate and validate the record.** Review the gene predictions, toxin-like call, locus tags, product names and any other unusual features; confirm the phage name, host and collection metadata with Ruhul. The names `PA_virus_provisional` and `PAVTMP` are temporary. The `.gbk` file's accession-like text is only the input identifier, **not a real GenBank accession number**. No NCBI submission validator has been run and no submission has been made.

## Files

- `PAvirus_gene_annotations.csv` — a concise, spreadsheet-readable table of all 99 predicted CDSs; includes coordinates, product/category, PHROG evidence and review flags. This is a convenience summary, not manually curated annotation.
- `results/PAvirus.gbk` — original PHAROKKA GenBank-format output, with the sequence and predicted features. The topology and accession-looking identifier are provisional as explained above.
- `results/PAvirus.tbl` — original five-column feature table for later curation and NCBI validation; not submission-ready.
- `results/PAvirus.gff` — original GFF3 annotation.
- `results/PAvirus_cds_final_merged_output.tsv` — detailed PHROG/CARD/VFDB evidence for each predicted CDS.
- `results/PAvirus_cds_functions.tsv` and `results/PAvirus_length_gc_cds_density.tsv` — PHAROKKA's summary statistics.
- `results/PAvirus_top_hits_mash_inphared.tsv` — closest reference result from Mash.
- `results/phanotate.faa` and `results/phanotate.ffn` — predicted proteins and CDS nucleotide sequences; retain the alternative-start caveat above.
- `results/top_hits_card.tsv` and `results/top_hits_vfdb.tsv` — header-only negative-hit tables from this run.
- `automated_output_checks.json`, `summarize_results.py`, `run_metadata.txt`, `run_console.log`, and `conda_explicit_packages.txt` — basic verification and reproducibility details. The first dependency-check attempt is retained separately; it did not annotate the sequence.

## Methods and provenance

PHAROKKA **v1.10.1** was run in single-phage mode using PHANOTATE **v1.6.7** for gene prediction, MMseqs2 **v18.8cc5c** and PyHMMER for PHROG searches, MMseqs2 for CARD and VFDB searches, and Mash **v2.3** against the INPHARED sketch included in the database. The default translation table was 11; four threads were used. The full run took approximately 7 minutes 14 seconds. No automatic reorientation was requested.

The reference database is the [PHAROKKA v1.8.0 database](https://zenodo.org/records/17110353); its downloaded archive matched the provider's MD5 checksum `a63c485241b900a11989bd1821bfbb09`. Its INPHARED sketch is dated August 9, 2025. The input sequence SHA-256, calculated over the uppercase nucleotide characters, is `140b7a34a40d53ff81ac90afd81acea74f1053fdb5db36538160511e7a146fe4`.

The first startup attempt failed at a PHAROKKA dependency version check because it did not recognize MMseqs2 v20. The environment was changed to the recommended v18.8cc5c, which was also used to build the PHROG profile database; the subsequent full run finished successfully. No failed-run annotations were used.

If using this analysis in a publication, cite [PHAROKKA](https://doi.org/10.1093/bioinformatics/btac776) and consult its [full citation guidance](https://github.com/gbouras13/pharokka#citation) for its component tools and databases.
