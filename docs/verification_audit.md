# Verification audit

**Scope:** audit performed November 24, 2026. The original analysis was automated; no raw read mapping, trace review, manual gene curation, NCBI validation or experimental confirmation was performed.

## What was checked

The original Word document was parsed independently as a DOCX ZIP/WordprocessingML file. Its only sequence paragraph contains 71,984 A/C/G/T characters and is exactly identical, base for base, to `data/PA_virus_provisional.fasta`. The Word document's SHA-256 is `02c28bdf3284fac029a8644edb7c95551d73db706d8784835a644d9af4790340`. The SHA-256 of the uppercase, unwrapped sequence is `140b7a34a40d53ff81ac90afd81acea74f1053fdb5db36538160511e7a146fe4`. Counts are A 16,010; C 19,535; G 20,006; T 16,433.

Independent extraction of the Word green highlighting recovered intervals 43,796–43,880, 44,475–44,576, 45,830–45,946, and 71,958–71,984 in 1-based inclusive coordinates. Whether the highlights correspond exactly to biological gap fills requires confirmation by the assembler. The source document says “gaps are indicated in green shades.”

The original successful run log ends `Pharokka has finished` and identifies PHAROKKA 1.10.1, PHANOTATE 1.6.7 and MMseqs2 18.8cc5c. The first startup attempt, with MMseqs2 20.ae60e, failed at dependency checking and was not used to generate the reported annotation. Both logs are retained.

The PHAROKKA GenBank sequence exactly matches the FASTA. The GenBank file, GFF, five-column feature table, merged CDS table, protein FASTA and convenience CSV contain 99 predicted CDSs and agree on their genomic coordinates and strands. The merged table supports 73 unknown-function category assignments and 26 other category assignments. `workflow/verify_artifacts.py` checks file hashes, the source/FASTA sequence, key values, and cross-file CDS coordinates and counts.

A fresh output-directory replay using the same installed tools, database, sequence and settings completed successfully. It again produced 99 CDSs, and all 11 selected files in `provenance/replay_comparison.json` were byte-identical to the original, including the GenBank, GFF, feature table, merged TSV, protein FASTA and Mash result. The full replay output is retained in `replay_results/`. This is evidence of repeatability with the same setup, not independent confirmation of sequence or biological function.

`PAVTMP_CDS_0063` is at 40,460–40,750 on the minus strand. The original merged table records PHROG 6271 and annotates it `toxin`, with both MMseqs2 and PyHMMER reporting that PHROG. That supports reporting a **predicted toxin-labeled candidate**, not confirmed toxicity or safety. CARD and VFDB files are header-only because no hits met this run's criteria. They do not override the separate PHROG result or establish absence of toxin, virulence or resistance genes.

The original Mash result names Pseudomonas phage L15, accession OQ992559, at distance 0.00997914 and 682/1000 matching sketch hashes. That is a reported similarity signal, not a measured percent nucleotide identity, a taxonomic conclusion, or a demonstrated host assignment.

## Annotation issues and interpretation

`PAVTMP_CDS_0001` is annotated on the minus strand from bases 2 to 100 but the extracted CDS has no stop codon: its last triplet is ATA. It is not marked partial in the original five-column table. The appropriate correction depends on the sequence boundary and genome structure, which have not been independently established.

Eight predicted CDSs start with GTG or TTG: 0045, 0062, 0077, 0079, 0080, 0085, 0089 and 0091. The PHANOTATE and GenBank outputs consistently translate those first codons as V or L in ordinary amino-acid translation. If a predicted codon is the true initiator under translation table 11, a curated initiator is normally represented as M. This is a **conditional initiation/representation issue**, not evidence that the nucleotide sequences disagree or that the prediction is necessarily wrong. Review starts before changing protein translations. The machine-readable QC retains its original field name `alternative_start_translation_mismatch_cds` for historical consistency.

The output GenBank-format LOCUS line says `linear`, but the input does not establish topology. `PA_virus_provisional` and the `PAVTMP` locus tags are temporary labels; the output identifier is not a GenBank accession. No automatic correction has been made to the raw outputs.

## What the audit cannot prove

Matching the input proves faithful extraction, not the underlying sequencing, correctness of Eurofins-filled joins, or genome completeness. Negative automated screens do not prove absence of biological functions. The annotation and its protein-function labels are predictions, not experimental observations. Raw sequencing reads, gap-fill traces/alignments and metadata were not supplied; no identity, host, virus taxonomy, or novelty claim is established here. These matters require biological review and, where necessary, further evidence.

The original source document and raw outputs are preserved, while `workflow/` contains portable scripts to repeat the procedure. The original convenience report and its scripts are retained as historical artifacts; paths printed in historical logs are paths from the original sandbox, not portable instructions.
