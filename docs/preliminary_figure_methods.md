# Preliminary PA-virus genome figure

The figure is a visualization of the **supplied provisional sequence and automated predictions**, not an independently reconstructed, validated, or submission-ready genome. The original PA-virus GenBank record's `linear` topology annotation is unverified; a linear display is not evidence of physical genome topology. Predicted products, including the toxin-labeled candidate, need biological and annotation review before any publication or GenBank submission.

## Reproduce the plot

From the repository root, create a separate Python environment (the plotted outputs were generated with Python 3.13.18):

```bash
python3 -m venv work/figure-venv
work/figure-venv/bin/python -m pip install -r environment/figure_requirements.txt
work/figure-venv/bin/python workflow/plot_pa_virus_figure.py
```

This reads the existing PA-virus GenBank and PHAROKKA TSV, the local public L15 GenBank reference, the actual local BLASTN results, and the Word extraction metadata. It writes `figures/PAvirus_preliminary_genome.png`, `.svg`, `.pdf`, and `.metadata.json`. The exact figure command and input/output locations can be modified; run `python workflow/plot_pa_virus_figure.py --help`. Existing output files of the same names are overwritten. The `environment/figure_requirements.txt` pins the three principal plotting dependencies, but does not pin all their transitive dependencies. The separate environment avoids modifying the original PHAROKKA environment. On systems where `python3 -m venv` is unavailable, install the appropriate OS Python venv package.

The HSP comparison was actually computed locally; the private PA-virus sequence was not sent to NCBI. For the precise reference retrieval, BLASTN command, independently checked HSPs, and reproduction instructions see [L15 alignment methods](l15_alignment_methods.md). The reference record is [Pseudomonas phage L15, NCBI OQ992559.1](https://www.ncbi.nlm.nih.gov/nuccore/OQ992559.1).

## Draft figure caption

**Preliminary PA-virus genome organization and comparison with Pseudomonas phage L15.** (A) PHAROKKA-predicted CDSs are displayed as arrows in their predicted transcriptional orientations, colored by PHROG functional category; selected product labels are predictions. Lanes separate overlapping CDSs on the same strand. Amber marks indicate the four sequence intervals highlighted in the original Word document; these are not unresolved `N` gaps. GC content was calculated using 1,000-bp windows at 250-bp steps, with only A/C/G/T in the denominator; the dashed line is the sequence-wide GC percentage. (B) PA-virus CDSs and CDS features from the public L15 reference record are shown at their original coordinates. Ribbons link the endpoints of local BLASTN high-scoring segment pairs (HSPs) with alignment length ≥1,000 columns, including gaps; gray fill indicates the identity of each whole HSP, not base-by-base identity. The two HSPs have 98.637% and 97.365% identity, respectively, calculated by BLAST over their individual alignment columns. Their span arrangement is consistent with an apparent coordinate-origin offset; neither this arrangement nor the linear presentation establishes genome topology. The two query HSP spans overlap by one nucleotide. These local identities are not genome-wide ANI. Query completeness, gene functions, and topology remain unverified.
