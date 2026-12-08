# L15 circular-style coordinate figure

The map displays the sequence of [Pseudomonas phage L15, NCBI OQ992559.1](https://www.ncbi.nlm.nih.gov/nuccore/OQ992559.1). The reference is 71,977 bp long. The original GenBank record labels its topology `linear` and contains 89 CDS annotations. The sequence was not rotated or circularized for this figure.

The arrows and PHROG colors come from a **new PHAROKKA run on the L15 reference**, using the same software and database as the PA-virus analysis. That run predicted 99 CDSs, compared with 89 CDSs in the original GenBank record. The PHROG categories and selected product names are automated predictions, not experimental confirmation. No PA-virus annotations or Word-highlighted intervals have been transferred to the L15 map.

The deliberate gap separates the first and last positions in the saved record. Plus-strand arrows are drawn in outer lanes, minus-strand arrows in inner lanes; arrows on the same strand that overlap are assigned separate lanes. Colors use the same PHROG category palette as the PA-virus figure. Coordinates increase clockwise and follow the L15 GenBank orientation. PA-virus and L15 have different apparent coordinate origins in their local alignment, so similarly placed features should not be assumed to correspond across the two maps.

The inner trace shows GC content in complete 1,000-bp windows with a 250-bp step. A/C/G/T bases form the denominator. Windows do not cross the sequence boundary. The dashed line is the sequence-wide mean GC content, approximately 54.93%.

## Reproduce the figure

The reference GenBank, FASTA, saved PHAROKKA outputs, and figure scripts are included in the project repository. In the separate plotting environment described in the [PA-virus figure instructions](preliminary_circular_figure.md), run:

```bash
work/figure-venv/bin/python workflow/plot_l15_circular.py
```

The script verifies that the PHAROKKA GenBank sequence is identical to reference OQ992559.1, checks CDS coordinates and strand against the PHAROKKA TSV, and verifies the selected callouts. PNG, SVG, PDF and metadata are written under `figures/L15_preliminary_circular` and existing files with those names are overwritten. Run `python workflow/plot_l15_circular.py --help` for options.

To rerun PHAROKKA itself, first prepare the exact database and software environment described in the repository README. From the repository root:

```bash
micromamba run -p "$PWD/work/env" bash workflow/run_l15_pharokka.sh \
  "$PWD/work/database/pharokka_v1.8.0_databases" "$PWD/work/L15_replay"
work/figure-venv/bin/python workflow/plot_l15_circular.py \
  --pharokka-gbk work/L15_replay/L15.gbk \
  --annotations-tsv work/L15_replay/L15_cds_final_merged_output.tsv \
  --output-prefix work/L15_replay_figure
```

The runner uses PHAROKKA 1.10.1 with MMseqs2 18.8cc5c, database v1.8.0, four threads, default single-phage mode, PHANOTATE, prefix `L15`, locus prefix `L15TMP`, and no reorientation, fast mode, or forced overwriting. The database is not bundled; download and checksum instructions are in the main README. Output timestamps and local paths can differ. The standalone plot does not require rerunning PHAROKKA when the saved outputs are available.

The saved results are in `results_L15/`; the validation summary and console log are in `provenance/`. The log preserves an initial timing-wrapper failure because `/usr/bin/time` was unavailable; PHAROKKA had not started during that attempt. The retry used Bash's timing support and finished successfully. Absolute paths in the raw tool logs and the database path in the validation summary are historical.
