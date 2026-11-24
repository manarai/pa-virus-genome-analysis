# Preliminary PA-virus circular coordinate view

This is a circular-style *display of the supplied linear sequence coordinates*, not a circularized assembly, a confirmed circular scaffold, or evidence that the physical genome is circular. The figure shows an open 18° gap between the supplied sequence's first and last boundaries. It does not rotate the sequence or add, connect, or infer an end-to-end junction. The original PHAROKKA GenBank record specifies `linear`, but biological topology remains unverified. Genome completeness and predicted gene functions also remain unverified.

## Reproduce

Use the same separate plotting environment described in the [two-panel figure methods](preliminary_figure_methods.md), then run from the repository root:

```bash
work/figure-venv/bin/python workflow/plot_pa_virus_circular.py
```

The command reads the original PA-virus PHAROKKA GenBank record, the merged CDS annotation TSV, and Word extraction metadata. It writes `figures/PAvirus_preliminary_circular.png`, `.svg`, `.pdf`, and `.metadata.json`, overwriting same-named outputs. Run `python workflow/plot_pa_virus_circular.py --help` to see options. The script uses validated DNA Features Viewer `GraphicFeature` objects and Matplotlib annular polygons; the open coordinate gap is drawn explicitly rather than by joining the ends with a full circle. No remote data source is used to make the map.

Increasing sequence coordinates run clockwise. Coding sequences are shown in the original 0-based, half-open Biopython positions as directional arrows, with plus-strand features in the outer lanes and minus-strand features in the inner lanes. Same-strand overlaps are placed in separate lanes. Colors represent the original PHROG functional categories, not experimentally established functions; the selected named products are automated predictions. The four orange marks denote the original Word-highlighted intervals (1-based inclusive: 43,796–43,880; 44,475–44,576; 45,830–45,946; and 71,958–71,984). Thin indicators mark their midpoints to make these short intervals visible. They are **not unresolved N gaps**. The fourth interval reaches the end of the provided sequence.

The blue inner trace is GC percentage in 1,000-bp windows with a 250-bp step; the denominator excludes non-ACGT bases. The 284 complete windows use only the supplied sequence and do not wrap across the gap. The last window covers 70,751–71,750, so the final 234 bases are not covered by a complete plotted window. The dashed guide is the overall sequence GC percentage (54.93%), not evidence for a genomic feature. The circular view does not include the L15 alignment; see the separate two-panel figure and its [L15 alignment methods](l15_alignment_methods.md).

## Draft caption

**Preliminary circular-style coordinate map of the PA-virus sequence.** Arrows indicate PHAROKKA-predicted coding sequences, with outer and inner lanes denoting the plus and minus strands, respectively. Colors indicate PHROG functional categories. Orange indicators identify intervals highlighted in the supplied Word document. The inner trace shows GC content in 1,000-bp windows at 250-bp steps; the dashed arc denotes the sequence-wide mean GC content. The deliberate gap separates the first and last sequence boundaries; this visualization does not establish circular topology or an end-to-end connection. All gene annotations and genome completeness remain subject to review.
