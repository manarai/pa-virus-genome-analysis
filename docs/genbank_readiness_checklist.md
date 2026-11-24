# PA-virus genome: checklist for GenBank submission

**Status: preliminary annotation, not yet submission-ready.** The supplied Word sequence was faithfully converted into a 71,984-base FASTA and annotated with PHAROKKA. A repeat of the same computational analysis matched the original results, but that does not establish the accuracy or completeness of the underlying genome. No submission or GenBank validation has been performed.

The steps below distinguish research-team quality checks from GenBank's submission requirements. The aim is a well-supported, honestly described record; GenBank acceptance alone would not prove that every base or predicted function is correct.

## 1. Confirm the authoritative sequence and check the assembly

Ask Ruhul or the assembler for the original FASTA or GenBank file, University of Utah contigs and assembly notes, original sequencing reads if available, and the Eurofins gap-filling sequences, chromatograms, and alignment notes if available. Compare the authoritative sequence with our Word-derived FASTA and document any differences.

Map available reads back to the sequence, check coverage, discrepancies, possible contamination and duplicate regions, and inspect the evidence supporting each join. Review the four green-highlighted intervals in their current **1-based inclusive** coordinates:

- 43,796–43,880
- 44,475–44,576
- 45,830–45,946
- 71,958–71,984

The Word document associates green with gap filling, but Ruhul should confirm precisely what each highlight denotes. The last interval reaches the end of the sequence and deserves particular attention. If the available evidence does not resolve a questionable join or end, document the uncertainty instead of copying bases from a related phage. Additional targeted sequencing may be needed for the team's desired level of confidence. General phage-assembly guidance recommends checking reads, coverage and possible duplicated sequence, not relying on a single assembled contig alone. [1]

**Raw-read deposition is not universally mandatory for a standard phage GenBank submission.** It is strongly useful for verifying this assembly, and a journal, funder, or particular submission workflow may impose additional requirements. Available raw reads can be deposited separately in the Sequence Read Archive (SRA). [2]

## 2. Determine what can be claimed about genome ends and completeness

Ask for evidence about the phage's ends, terminal repeats, any supported end-to-end junction, and how the sequence was assembled. If suitable reads are available, inspect read mapping and end patterns; where appropriate, use a phage-termini tool and consider independent end-specific confirmation. A sequence that assembles into one contig, or has reads spanning a junction, does not by itself establish the physical structure of the phage genome. [1]

The current PHAROKKA-generated GenBank-format file says `linear`, but that label was not independently verified. Do not claim a proven physical topology or a complete genome solely from the software output. NCBI accepts complete **or partial** viral sequences; if the evidence supports only a partial record, discuss the appropriate representation with the team or GenBank rather than overstating completeness. A partial label is not a substitute for establishing that the submitted portion is reliable. [3]

## 3. Curate the predicted genes

The run predicted 99 protein-coding sequences (CDSs), including 73 in the unknown-function category. These are predictions, and unknown or hypothetical proteins are not automatically a submission defect. Review gene boundaries, strand, reading frames, starts, stops, overlapping features and products against the sequence evidence and related phages. Record the evidence for each changed annotation and retain `hypothetical protein` where a specific function is not supported. [1]

Give special attention to:

- **`PAVTMP_CDS_0001`**, positions 2–100 on the minus strand: it lacks a terminal stop near the sequence boundary and is not marked partial in the original feature table. Inspect the assembly end, reading frame and homologs. Depending on the evidence, the feature may need correction, a supported boundary-spanning representation, or a correctly marked partial annotation. Do not invent a stop codon. NCBI explains how genuinely incomplete CDSs are represented in a feature table. [4]
- **Eight predicted GTG/TTG starts** (`0045`, `0062`, `0077`, `0079`, `0080`, `0085`, `0089`, `0091`): review whether each is a genuine initiator and whether its conceptual protein translation is represented correctly. Do not change nucleotide bases merely to force a protein to start with methionine.
- **`PAVTMP_CDS_0063`**, positions 40,460–40,750 on the minus strand: PHROG assigned a `toxin` label. Compare its sequence and evidence with curated homologs before deciding on a conservative product name. The label does not prove toxicity; the absence of CARD/VFDB hits does not prove safety. Experimental studies are needed for claims of specific activity or safety.
- **`PAVTMP_CDS_0082`** overlaps the highlighted interval 45,830–45,946. Review the underlying gap-fill evidence as well as the prediction.

If the genome sequence is corrected, reoriented, or its boundaries change, regenerate or remap the annotation and recheck every affected coordinate. Do not reuse the old feature table unchanged.

## 4. Collect the source and publication details

Ask the research team to confirm:

- The phage's intended isolate designation and the appropriate NCBI organism/taxonomy name. `PA_virus_provisional` and `PAVTMP` are working labels, not assigned accessions. The Mash match to phage L15 does not establish the new isolate's name or species.
- The confirmed bacterial host and strain, and what is known about the original isolation source; distinguish a laboratory propagation host from a demonstrated natural host.
- Where and when the sample was collected, to the precision actually known, and the sequencing and assembly methods.
- The submitter's contact and affiliation, the full author list, manuscript title and publication status, and the intended release date or hold request.

Follow the portal's prompts for the specific virus record. If a requested detail is genuinely unavailable, use the portal's permitted missing-value convention or consult NCBI rather than guessing. An already published article is not necessary: an unpublished status can be recorded. [2] [5]

## 5. Prepare, validate, and submit

Once the sequence and annotations are reviewed, prepare a final nucleotide FASTA and the matching annotation. A five-column tab-delimited feature table is one accepted annotation method; its sequence identifier must exactly match the FASTA identifier. Each CDS needs an appropriate product, and genuinely partial features must be represented correctly. [4]

Use the current [NCBI Submission Portal GenBank](https://submit.ncbi.nlm.nih.gov/subs/genbank/) **Virus** workflow for the phage. NCBI lists phages under that workflow with submitter-provided annotation. Some older NCBI pages still mention BankIt or `tbl2asn`; NCBI is transitioning BankIt submissions to the portal, and `table2asn` is the supported replacement for `tbl2asn` when using a command-line preparation route. [3] [6] [7]

Run the applicable portal or `table2asn` validation, correct errors, investigate warnings, and have Ruhul or the responsible investigator review the exact final record. Agree on the submitter, authors and release date **before** submission. GenBank can withhold release on request, but an accession or sequence appearing in print or online before that date can trigger earlier release under its policy. Obtain the real accession from NCBI after processing; the current FASTA identifier is not an accession. [2] [6]

## What to request from Ruhul now

> Hi Ruhul, the preliminary PHAROKKA analysis has identified 99 predicted genes, but we still need to verify the assembly and review the annotation before submitting it. Could you please send the original genome FASTA, the contigs and sequencing reads if available, and the Eurofins gap-fill sequences, chromatograms or alignments? Do you have evidence or notes about the genome ends and topology, and any earlier curated annotation?
>
> Could you also confirm the phage isolate name and bacterial host, sample source, collection date and location, sequencing and assembly methods, and the intended GenBank submitter, author list and release timing? Once we have these, we can check the joins and ends, curate the gene calls, prepare the submission files and run NCBI validation.

## References

[1]: https://pmc.ncbi.nlm.nih.gov/articles/PMC8785237/ "Phage annotation guide: assembly and high-quality annotation"
[2]: https://www.ncbi.nlm.nih.gov/genbank/submit "NCBI: how to submit data to GenBank"
[3]: https://submit.ncbi.nlm.nih.gov/about/genbank/ "NCBI Submission Portal: GenBank sequence types"
[4]: https://www.ncbi.nlm.nih.gov/genbank/feature_table/ "NCBI: annotation using a five-column feature table"
[5]: https://www.ncbi.nlm.nih.gov/labs/virus/vssi/docs/submit/ "NCBI Virus: source metadata and submission overview"
[6]: https://www.ncbi.nlm.nih.gov/genbank/table2asn "NCBI: table2asn submission preparation and validation"
[7]: https://ncbiinsights.ncbi.nlm.nih.gov/2026/01/27/bankit-submitters-upcoming-changes-to-how-you-submit-to-genbank/ "NCBI: transition from BankIt to Submission Portal GenBank"
