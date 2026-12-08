#!/usr/bin/env python3
"""Plot PHAROKKA L15 predictions on an open circular-style coordinate axis.

The input sequence is NCBI accession OQ992559.1. The CDSs and PHROG categories
must come from the separately saved PHAROKKA run on that reference, not from
PA-virus or the original GenBank CDS annotation. The record is annotated linear;
the open circular-style plot is a visualization, not proof of circularity.
"""
from __future__ import annotations

import argparse
from collections import Counter
import hashlib
import json
import math
from pathlib import Path
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch, Polygon
from Bio import __version__ as biopython_version
from dna_features_viewer import __version__ as dfv_version

from plot_pa_virus_figure import (CATEGORY_COLORS, CATEGORY_LABELS, assign_lanes,
    gc_windows, get_query_cds, graphic_feature, read_category_table, read_record, sha256_file)
from plot_pa_virus_circular import xy, draw_arc, gene_polygon

# Locus tags from the independently executed L15 PHAROKKA run; labels will be
# checked against its TSV predictions before they are drawn.
CALLOUTS = {
    "L15TMP_CDS_0004": ("Virion RNA polymerase", "virion RNA polymerase"),
    "L15TMP_CDS_0016": ("DNA primase", "DNA primase"),
    "L15TMP_CDS_0022": ("Tail fiber", "tail fiber protein"),
    "L15TMP_CDS_0040": ("DNA polymerase", "DNA polymerase"),
    "L15TMP_CDS_0067": ("Toxin (predicted)", "toxin"),
    "L15TMP_CDS_0093": ("Portal protein", "portal protein"),
}


def render(record, features, rows, source_record, window, step, gap):
    length = len(record.seq)
    lanes, lane_count = assign_lanes(features)
    lane_spacing, thickness = 0.072, 0.055
    pos_base, neg_base = 1.05, 0.97
    outer_edge = pos_base + (lane_count - 1) * lane_spacing + thickness / 2
    inner_edge = neg_base - (lane_count - 1) * lane_spacing - thickness / 2
    if inner_edge < 0.60:
        raise ValueError("Too many overlapping same-strand features for this layout")
    gc_outer, gc_inner = inner_edge - 0.075, inner_edge - 0.265
    # Keep the same radial space as the PA-virus map, without PA-specific highlights.
    ruler = outer_edge + 0.138
    sequence = str(record.seq).upper()
    positions, values = gc_windows(sequence, window, step)
    finite = [v for v in values if math.isfinite(v)]
    known = sum(sequence.count(base) for base in "ACGT")
    if not known or not finite:
        raise ValueError("No valid GC windows can be calculated")
    mean_gc = 100 * (sequence.count("G") + sequence.count("C")) / known
    gc_min = max(0, math.floor(min(finite) / 5) * 5 - 5)
    gc_max = min(100, math.ceil(max(finite) / 5) * 5 + 5)
    if gc_min >= gc_max:
        gc_min, gc_max = 0, 100
    radius = lambda value: gc_inner + (value - gc_min) / (gc_max - gc_min) * (gc_outer - gc_inner)

    plt.rcParams.update({"font.family": "DejaVu Sans", "pdf.fonttype": 42,
                         "ps.fonttype": 42, "svg.fonttype": "none", "savefig.facecolor": "white"})
    fig = plt.figure(figsize=(13.2, 9.4), facecolor="white")
    fig.text(0.045, 0.965, "Pseudomonas phage L15: circular coordinate view", fontsize=17,
             fontweight="bold", color="#263747", va="top")
    fig.text(0.045, 0.926, "PHAROKKA predictions on NCBI OQ992559.1  •  circular display is a visual aid",
             fontsize=9.3, color="#985444", va="top")
    ax = fig.add_axes([0.025, 0.10, 0.675, 0.79])
    ax.set_aspect("equal")
    ax.set_xlim(-1.70, 1.70)
    ax.set_ylim(-1.64, 1.68)
    ax.set_axis_off()
    for r in (1.01, gc_inner, gc_outer):
        draw_arc(ax, 0, length, r, length, gap, color="#DFE5EB", lw=0.8, zorder=0)
    draw_arc(ax, 0, length, radius(mean_gc), length, gap, color="#A2AFBC", lw=0.8, ls=(0, (3, 3)), zorder=0)
    gc_points = [xy(p + 0.5, radius(v), length, gap) if math.isfinite(v) else (math.nan, math.nan)
                 for p, v in zip(positions, values)]
    ax.plot([p[0] for p in gc_points], [p[1] for p in gc_points], color="#346FA4", lw=1.0, zorder=2)

    for feature in features:
        tag = feature.qualifiers["locus_tag"][0]
        strand, lane = lanes[tag]
        gf = graphic_feature(feature, CATEGORY_COLORS[rows[tag]["category"]])
        r = pos_base + lane * lane_spacing if strand == 1 else neg_base - lane * lane_spacing
        vertices = gene_polygon(gf.start, gf.end, gf.strand, r - thickness / 2, r + thickness / 2, length, gap)
        ax.add_patch(Polygon(vertices, closed=True, facecolor=gf.color, edgecolor="white", linewidth=0.35, zorder=3))

    for p in range(10000, length, 10000):
        a, b = xy(p, ruler - 0.022, length, gap), xy(p, ruler + 0.008, length, gap)
        ax.plot([a[0], b[0]], [a[1], b[1]], color="#697989", lw=0.8)
        tx, ty = xy(p, ruler + 0.075, length, gap)
        ax.text(tx, ty, f"{p // 1000} kb", ha="center", va="center", fontsize=8, color="#596979")
    for p in (0, length):
        a, b = xy(p, 0.85, length, gap), xy(p, ruler + 0.02, length, gap)
        ax.plot([a[0], b[0]], [a[1], b[1]], color="#9B594F", lw=1.1, zorder=4)
    first, last = xy(0, ruler + 0.095, length, gap), xy(length, ruler + 0.095, length, gap)
    ax.text(first[0] + 0.025, first[1], "1 bp", ha="left", va="center", fontsize=8, color="#945247")
    ax.text(last[0] - 0.025, last[1], f"{length:,} bp", ha="right", va="center", fontsize=8, color="#945247")

    for feature in features:
        tag = feature.qualifiers["locus_tag"][0]
        if tag not in CALLOUTS:
            continue
        label, expected_annot = CALLOUTS[tag]
        if rows[tag]["annot"] != expected_annot:
            raise ValueError(f"Predicted annotation for selected {tag} is not {expected_annot!r}")
        strand, lane = lanes[tag]
        r = pos_base + lane * lane_spacing if strand == 1 else neg_base - lane * lane_spacing
        center = (int(feature.location.start) + int(feature.location.end)) / 2
        px, py = xy(center, r, length, gap)
        tx, ty = xy(center, ruler + 0.24, length, gap)
        ax.annotate(label, xy=(px, py), xytext=(tx, ty), ha="left" if tx >= 0 else "right",
                    va="center", fontsize=8, color="#354554",
                    arrowprops={"arrowstyle": "-", "lw": 0.65, "color": "#91A0AD"}, annotation_clip=False)
    missing = set(CALLOUTS) - set(rows)
    if missing:
        raise ValueError(f"Selected L15 locus tags not found: {sorted(missing)}")

    ax.text(0, 0.25, "Pseudomonas phage", ha="center", va="center", fontsize=10, color="#526577")
    ax.text(0, 0.15, "L15", ha="center", va="center", fontsize=17, fontweight="bold", color="#263747")
    ax.text(0, 0.04, f"{length:,} bp", ha="center", va="center", fontsize=14, color="#263747")
    ax.text(0, -0.08, f"{len(features)} predicted CDSs", ha="center", va="center", fontsize=10, color="#526577")
    ax.text(0, -0.18, f"GC {mean_gc:.2f}%", ha="center", va="center", fontsize=10, color="#526577")
    ax.text(0, -0.28, "NCBI record: linear", ha="center", va="center", fontsize=9, color="#985444")

    fig.text(0.735, 0.846, "READING THE MAP", fontsize=9, fontweight="bold", color="#263747")
    fig.text(0.735, 0.807, "Outer lanes  ·  + strand\nInner lanes  ·  − strand\nArrowheads show predicted direction",
             fontsize=9, color="#526577", linespacing=1.75, va="top")
    fig.text(0.735, 0.708, f"Inner trace  ·  GC content\n{window:,}-bp window / {step:,}-bp step\nRadial range: {gc_min:.0f}–{gc_max:.0f}%\nDashed arc: mean {mean_gc:.2f}%",
             fontsize=9, color="#526577", linespacing=1.7, va="top")
    fig.text(0.735, 0.585, "PHROG FUNCTIONAL CATEGORY", fontsize=9, fontweight="bold", color="#263747")
    categories = set(rows[f.qualifiers["locus_tag"][0]]["category"] for f in features)
    handles = [Patch(facecolor=CATEGORY_COLORS[k], edgecolor="none", label=CATEGORY_LABELS[k])
               for k in CATEGORY_COLORS if k in categories]
    fig.legend(handles=handles, loc="upper left", bbox_to_anchor=(0.728, 0.56),
               frameon=False, ncol=1, fontsize=8.8, handlelength=1.4, labelspacing=0.75)
    fig.text(0.735, 0.278, "Source: NCBI OQ992559.1\nAnnotations: PHAROKKA 1.10.1\nPredictions are not the original\nGenBank CDS annotations.",
             fontsize=8.3, color="#607282", linespacing=1.5, va="top")
    fig.text(0.735, 0.185, "The NCBI record is labeled linear.\nThe open circular layout is only a\ncoordinate display, not topology proof.",
             fontsize=8.3, color="#985444", linespacing=1.5, va="top")
    fig.text(0.045, 0.055, "Arrows and named products are automated PHAROKKA predictions; no sequence rotation or circularization was performed.",
             fontsize=8, color="#617181")
    return fig, {"reference_accession": source_record.id, "length_bp": length,
                 "pharokka_predicted_cds_count": len(features),
                 "original_ncbi_cds_count": sum(f.type == "CDS" for f in source_record.features),
                 "phrog_categories": dict(Counter(rows[f.qualifiers["locus_tag"][0]]["category"] for f in features)),
                 "genbank_topology_annotation": source_record.annotations.get("topology"),
                 "gap_degrees": gap, "same_strand_lane_count": lane_count,
                 "gc_window_bp": window, "gc_step_bp": step, "gc_mean_percent": mean_gc,
                 "gc_radial_range_percent": [gc_min, gc_max],
                 "gc_denominator": "A/C/G/T bases only; windows do not wrap across ends",
                 "callouts": {tag: {"display_label": val[0], "pharokka_annotation": val[1]} for tag, val in CALLOUTS.items()}}


def main(argv=None):
    root = Path(__file__).resolve().parents[1]
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--reference-gbk", type=Path, default=root / "data/reference_Pseudomonas_phage_L15_OQ992559.1.gbk")
    parser.add_argument("--pharokka-gbk", type=Path, default=root / "results_L15/L15.gbk")
    parser.add_argument("--annotations-tsv", type=Path, default=root / "results_L15/L15_cds_final_merged_output.tsv")
    parser.add_argument("--output-prefix", type=Path, default=root / "figures/L15_preliminary_circular")
    parser.add_argument("--gc-window", type=int, default=1000)
    parser.add_argument("--gc-step", type=int, default=250)
    parser.add_argument("--gap-degrees", type=float, default=18.0)
    parser.add_argument("--dpi", type=int, default=400)
    args = parser.parse_args(argv)
    if not 8 <= args.gap_degrees <= 60 or args.dpi < 72:
        parser.error("--gap-degrees must be between 8 and 60 and --dpi must be at least 72")
    try:
        source = read_record(args.reference_gbk)
        record = read_record(args.pharokka_gbk)
        if source.id != "OQ992559.1" or str(record.seq).upper() != str(source.seq).upper():
            raise ValueError("PHAROKKA sequence does not exactly match reference OQ992559.1")
        rows = read_category_table(args.annotations_tsv)
        features = get_query_cds(record, rows)
        fig, metadata = render(record, features, rows, source, args.gc_window, args.gc_step, args.gap_degrees)
    except (OSError, ValueError, KeyError) as err:
        parser.exit(1, f"Input or layout error: {err}\n")
    args.output_prefix.parent.mkdir(parents=True, exist_ok=True)
    for extension in ("png", "svg", "pdf"):
        target = args.output_prefix.with_suffix("." + extension)
        fig.savefig(target, dpi=args.dpi, facecolor="white")
        print(f"Wrote {target}")
    plt.close(fig)
    metadata.update({"status": "PHAROKKA predictions on published L15 reference; coordinate display does not establish topology",
        "normalized_reference_sequence_sha256": hashlib.sha256(str(source.seq).upper().encode("ascii")).hexdigest(),
        "coordinate_system": "Biopython zero-based half-open feature locations; clockwise, unrotated sequence",
        "input_sha256": {name: sha256_file(path) for name, path in {
            "reference_genbank": args.reference_gbk, "pharokka_genbank": args.pharokka_gbk,
            "pharokka_annotations_tsv": args.annotations_tsv}.items()},
        "software": {"python": sys.version.split()[0], "matplotlib": matplotlib.__version__,
                     "biopython": biopython_version, "dna_features_viewer": dfv_version}})
    path = args.output_prefix.with_suffix(".metadata.json")
    path.write_text(json.dumps(metadata, indent=2) + "\n", encoding="utf-8")
    print(f"Wrote {path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
