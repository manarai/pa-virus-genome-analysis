# PA virus genome: assessment and next steps

Prepared by Manus AI · November 24, 2026

## What I think Ruhul wants

Ruhul appears to believe that **project #1 has a finished, gap-filled PA virus genome**. He wants you to take that sequence, identify and describe its genes and other genomic features, and prepare a GenBank submission so that the research team has an accession number to use in its research article. His follow-up suggests PHAROKKA because the team may have used it before; he also offers Phagenomics as another option. He is suggesting tools, not insisting that you use both.

I do not read his message as asking you to start genome assembly over from scratch. The project's broader goal is to reconstruct the phage genome, however, so it is important to check that this gap-filled sequence really represents the genome before treating it as final. The email does not specify the phage's formal name, bacterial host, publication authors, release date, or exactly what analyses the article will need.

## What we actually have

The attached Word document contains one continuous sequence of **71,984 bases**. That exactly matches the length written in the document. It contains only A, C, G and T: no N symbols or visible gap characters. Its calculated GC content is **54.93%**. The document describes the black sequence as University of Utah contigs and says gaps are indicated in green, with the genome gap-filled using Eurofins sequences.

I extracted the sequence without changing the bases into a [provisional PA virus FASTA](/home/ubuntu/PA_virus_provisional.fasta). FASTA is the normal input format for phage annotation tools. The identifier `PA_virus_provisional` is just a temporary working label, **not a confirmed scientific name**. The file is an unannotated working copy, not a finished GenBank submission. Its sequence SHA-256 is `140b7a34a40d53ff81ac90afd81acea74f1053fdb5db36538160511e7a146fe4`.

In the original document's sequence coordinates, four regions are green-highlighted: **43,796–43,880; 44,475–44,576; 45,830–45,946; and 71,958–71,984**. These are inclusive, 1-based coordinates. The document associates green highlighting with gaps, but we need Ruhul or the assembler to confirm precisely what each highlight means. These are positions in the present sequence and will change if the sequence is corrected, reversed, or reoriented. The final highlighted region reaches the end of the file, making the evidence for that end especially important to inspect.

**Yes, we can begin annotation with what we have.** But one continuous A/C/G/T string, even one with no Ns, does not by itself establish that all joins and bases are correct or that the genome is biologically complete. The attachment does not provide the original reads, gap-fill evidence, sequencing depth, contig alignments, or evidence for its genome ends and topology. Nor does it provide an existing gene annotation. We should regard the file as a promising working assembly, not yet an independently verified complete genome. Phage assembly guidance recommends checking read mapping, coverage, possible duplications, and the way genome termini are represented. [1]

## Recommended way forward

1. **Confirm which sequence is authoritative and get the supporting files.** Ask Ruhul for the original sequence as FASTA or GenBank, the University of Utah contigs and original sequencing reads if available, the Eurofins gap-filling sequences and chromatograms or other quality evidence, and any alignment or notes showing how the contigs were joined. Compare the original sequence with the Word-derived FASTA before using either as the final version. Ask whether an earlier PHAROKKA run or curated annotation exists.

2. **Verify the reconstructed genome.** Map the original reads back to the assembly if they are available; inspect coverage, discrepancies, possible contamination, and each gap-fill and its flanking joins. Review the Eurofins traces and alignments at the highlighted regions. Check what is known about the genome ends, terminal repeats or circular permutation, and whether the ends of this particular sequence join. A single contig does not prove circularity. If the evidence is missing, describe the limitation honestly rather than asserting a complete or circular genome. NCBI accepts partial as well as complete viral-genome submissions. [1] [2]

3. **Run PHAROKKA for a first annotation.** It accepts an assembled phage FASTA and predicts protein-coding regions and other features, then searches phage and other reference databases for likely functions. Its output includes an annotated GenBank-format file, predicted proteins, and an NCBI-style feature table. Keep the input, command, software and database versions, and outputs for reproducibility. PHAROKKA is a sensible first choice because Ruhul mentioned it and it is designed for phages. I have **not** run it yet. [3]

4. **Review and improve the predictions.** Check gene coordinates, orientation, starts and stops, unusual overlaps, possible sequencing errors or frameshifts, and RNA features. Compare confidently matched genes with related phages. Leave uncertain proteins as hypothetical rather than assigning unsupported functions. PHAROKKA's documentation suggests Phold as an optional follow-on to improve functional predictions; neither automated tool removes the need for scientific review. If therapeutic use is relevant, separately review any predicted toxin, virulence, antibiotic-resistance or lysogeny-associated genes. [1] [3]

5. **Collect the submission information.** Ask for the phage's intended isolate name and confirmed host bacterium and strain; sample source, collection location and date; sequencing and assembly methods; and relevant investigator, author and manuscript details. Record what is known rather than guessing. NCBI asks for the sequence, submitter/publication information, annotation and source metadata for ordinary viral submissions. Sequencing and assembly details are also useful for validating the record and writing the paper. [2]

6. **Prepare and validate the GenBank submission.** Phages belong in NCBI's **GenBank virus/phage** workflow, not the bacterial-genome annotation workflow just because their host is a bacterium. Combine the reviewed FASTA and matching five-column feature table with the confirmed metadata; check the validator's errors and warnings. The FASTA and feature-table sequence identifiers must match. Confirm the responsible submitter, authorship and desired public-release date with the team. NCBI can withhold a submission temporarily on request, but release conditions should be checked carefully against publication plans. Raw sequencing reads, if deposited, go separately to the Sequence Read Archive. [2] [4] [5] [6]

## PHAROKKA versus Phagenomics

**My recommendation is to start with PHAROKKA locally** and then decide whether Phagenomics adds something useful. Local processing avoids uploading unpublished sequence to a commercial service and keeps the workflow closer to what Ruhul remembers using. PHAROKKA is free and open source, although its databases and dependencies must be installed and versioned. A good automated result still needs review. [3]

[Phagenomics Core](https://www.phagenomics.net/core) is a separate hosted service with a graphical interface. Its site says it accepts preassembled FASTA and can output GenBank and other files; it lists Prodigal, Prokka and other tools, but does not list PHAROKKA. Its site says pricing is tailored, and some algorithms are proprietary. Importantly, the vendor states that uploaded phage data may be used for future AI training. Check its current terms and get Ruhul's approval before uploading unpublished data. It is an option, not a required step. [7]

## What to ask Ruhul now

> Hi Ruhul, thanks for sending the gap-filled genome. I can start a preliminary PHAROKKA annotation from the sequence you sent; I extracted 71,984 bases, which matches the length in the document. Before we call the assembly complete and prepare the GenBank submission, could you send the original FASTA or GenBank file, the University of Utah contigs and raw reads, and the Eurofins sequences and chromatograms or alignments used to fill the gaps, if available? Do you also have any previous annotation or notes on the genome ends?
>
> Could you confirm the phage isolate name and bacterial host, where and when it was collected, the sequencing and assembly methods, and who should be the GenBank submitter and authors? We can then check the assembly, review the annotation, and agree on the submission and release timing.

If the supporting data are unavailable, we can still produce a **preliminary annotation**, but we should document what cannot be verified and decide with Ruhul and, if needed, NCBI whether a partial or otherwise appropriately qualified record is warranted. No sequence has been uploaded to Phagenomics or submitted to GenBank as part of this assessment.

## References

[1]: https://pmc.ncbi.nlm.nih.gov/articles/PMC8785237/ "Phage annotation guide: assembly and high-quality annotation"
[2]: https://www.ncbi.nlm.nih.gov/labs/virus/vssi/docs/submit/ "NCBI Virus: submit sequences"
[3]: https://github.com/gbouras13/pharokka "PHAROKKA documentation and source code"
[4]: https://submit.ncbi.nlm.nih.gov/about/genbank/ "NCBI Submission Portal: GenBank sequence types"
[5]: https://www.ncbi.nlm.nih.gov/genbank/feature_table/ "NCBI: submission of annotation using a five-column feature table"
[6]: https://www.ncbi.nlm.nih.gov/genbank/submit "NCBI: how to submit data to GenBank"
[7]: https://www.phagenomics.net/core "Phagenomics Core features, inputs, outputs and data-use FAQ"
