#!/usr/bin/env python3
"""Plot the provisional PA-virus sequence on an open circular coordinate axis.

The open gap separates the first and last positions of the supplied sequence;
there is no inference that the genome is circular or that its ends are joined.
Coordinates are drawn from the original PHAROKKA GenBank and TSV, not inferred
or rotated. Gene arrows use DNA Features Viewer feature objects and Matplotlib
annular polygons so that the sequence boundary remains visibly open. GC windows
are linear; no window or plotted line crosses the sequence ends.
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

from plot_pa_virus_figure import (
    CALLOUTS, CATEGORY_COLORS, CATEGORY_LABELS, assign_lanes, gc_windows,
    get_query_cds, graphic_feature, read_category_table, read_record, sha256_file,
)


def angle_at(position, length, gap_degrees):
    """Radians for a 0-based between-base position; coordinates run clockwise."""
    if length <= 0 or not 0 <= position <= length:
        raise ValueError("Coordinate outside sequence boundaries")
    return math.radians(90 - gap_degrees / 2) - math.radians(360 - gap_degrees) * position / length


def xy(position, radius, length, gap):
    angle = angle_at(position, length, gap)
    return radius * math.cos(angle), radius * math.sin(angle)


def arc_points(start, end, radius, length, gap):
    """Evenly sample an arc with both coordinates interpreted as boundaries."""
    steps = max(1, math.ceil(abs(end - start) / 250))
    return [xy(start + (end - start) * i / steps, radius, length, gap)
            for i in range(steps + 1)]


def gene_polygon(start, end, strand, inner_radius, outer_radius, length, gap):
    """Arrow-shaped annular feature contained in the [start, end) interval."""
    if not 0 <= start < end <= length or strand not in (-1, 1):
        raise ValueError("CDS must be contiguous, stranded and within the sequence")
    if not 0 < inner_radius < outer_radius:
        raise ValueError("Invalid annular track radii")
    # Keep heads proportional to short CDSs while giving long CDSs readable tips.
    head = min((end - start) * 0.55, length * 0.005)
    mid = (inner_radius + outer_radius) / 2
    if strand == 1:
        shoulder = end - head
        return (arc_points(start, shoulder, outer_radius, length, gap)
                + [xy(end, mid, length, gap)]
                + arc_points(shoulder, start, inner_radius, length, gap))
    shoulder = start + head
    return (arc_points(shoulder, end, outer_radius, length, gap)
            + arc_points(end, shoulder, inner_radius, length, gap)
            + [xy(start, mid, length, gap)])


def draw_arc(ax, start, end, radius, length, gap, **kwargs):
    points = arc_points(start, end, radius, length, gap)
    ax.plot([p[0] for p in points], [p[1] for p in points], **kwargs)


def draw_bar(ax, start, end, inner, outer, length, gap, **kwargs):
    vertices = (arc_points(start, end, outer, length, gap)
                + arc_points(end, start, inner, length, gap))
    ax.add_patch(Polygon(vertices, closed=True, **kwargs))


def render(record, features, rows, highlights, gc_window, gc_step, gap):
    length = len(record.seq)
    lanes, lane_count = assign_lanes(features)
    lane_spacing = 0.072
    thickness = 0.055
    pos_base, neg_base = 1.05, 0.97
    outer_feature_edge = pos_base + (lane_count - 1) * lane_spacing + thickness / 2
    inner_feature_edge = neg_base - (lane_count - 1) * lane_spacing - thickness / 2
    if inner_feature_edge < 0.60:
        raise ValueError("Too many overlapping CDS lanes for this layout")
    gc_outer = inner_feature_edge - 0.075
    gc_inner = gc_outer - 0.19
    highlight_inner = outer_feature_edge + 0.05
    highlight_outer = highlight_inner + 0.043
    ruler = highlight_outer + 0.045

    sequence = str(record.seq).upper()
    gc_x, gc = gc_windows(sequence, gc_window, gc_step)
    finite = [v for v in gc if math.isfinite(v)]
    known = sum(sequence.count(b) for b in "ACGT")
    if not finite or not known:
        raise ValueError("No valid GC windows can be calculated")
    mean = 100 * (sequence.count("G") + sequence.count("C")) / known
    gc_lo = max(0, math.floor(min(finite) / 5) * 5 - 5)
    gc_hi = min(100, math.ceil(max(finite) / 5) * 5 + 5)
    if gc_hi <= gc_lo:
        gc_lo, gc_hi = 0, 100
    radius_for_gc = lambda value: gc_inner + (value - gc_lo) / (gc_hi - gc_lo) * (gc_outer - gc_inner)

    plt.rcParams.update({"font.family": "DejaVu Sans", "pdf.fonttype": 42,
                         "ps.fonttype": 42, "svg.fonttype": "none", "savefig.facecolor": "white"})
    fig = plt.figure(figsize=(13.2, 9.4), facecolor="white")
    fig.text(0.045, 0.965, "PA-virus genome: circular coordinate view", fontsize=17,
             fontweight="bold", color="#263747", va="top")
    fig.text(0.045, 0.926, "PRELIMINARY  •  display is not evidence of circular topology or a joined genome",
             fontsize=9.3, color="#985444", va="top")
    ax = fig.add_axes([0.025, 0.10, 0.675, 0.79])
    ax.set_aspect("equal")
    ax.set_xlim(-1.70, 1.70)
    ax.set_ylim(-1.64, 1.68)
    ax.set_axis_off()

    # Subtle coordinate spine and GC guide arcs all stop at the sequence ends.
    draw_arc(ax, 0, length, 1.01, length, gap, color="#D2D9E0", lw=0.9, zorder=0)
    draw_arc(ax, 0, length, gc_inner, length, gap, color="#E2E8EE", lw=0.7, zorder=0)
    draw_arc(ax, 0, length, gc_outer, length, gap, color="#E2E8EE", lw=0.7, zorder=0)
    draw_arc(ax, 0, length, radius_for_gc(mean), length, gap, color="#A2AFBC", lw=0.8, ls=(0, (3, 3)), zorder=0)
    # A sequence window center uses base-center coordinates, offset by half a base
    # to convert to the axis's 0-based between-base boundary coordinate system.
    gc_points = [xy(x + 0.5, radius_for_gc(value), length, gap)
                 if math.isfinite(value) else (math.nan, math.nan)
                 for x, value in zip(gc_x, gc)]
    ax.plot([p[0] for p in gc_points], [p[1] for p in gc_points],
            color="#346FA4", lw=1.0, zorder=2)

    for feature in features:
        tag = feature.qualifiers["locus_tag"][0]
        strand, lane = lanes[tag]
        # GraphicFeature retains the validated BioPython zero-based half-open coordinates.
        gf = graphic_feature(feature, CATEGORY_COLORS[rows[tag]["category"]])
        radius = pos_base + lane * lane_spacing if strand == 1 else neg_base - lane * lane_spacing
        vertices = gene_polygon(gf.start, gf.end, gf.strand, radius - thickness / 2,
                                radius + thickness / 2, length, gap)
        ax.add_patch(Polygon(vertices, closed=True, facecolor=gf.color,
                             edgecolor="white", linewidth=0.35, zorder=3))

    # Word highlights are 1-based inclusive intervals, not N-gaps.
    for start, end in highlights:
        draw_bar(ax, int(start) - 1, int(end), highlight_inner, highlight_outer,
                 length, gap, facecolor="#D58827", edgecolor="none", zorder=5)
        midpoint = (int(start) - 1 + int(end)) / 2
        a, b = xy(midpoint, highlight_inner - 0.012, length, gap), xy(midpoint, highlight_outer + 0.018, length, gap)
        ax.plot([a[0], b[0]], [a[1], b[1]], color="#D58827", lw=1.1, zorder=6)

    # Coordinates are sequence-boundary positions in kb. No 0-to-end join is drawn.
    for p in range(10000, length, 10000):
        a, b = xy(p, ruler - 0.022, length, gap), xy(p, ruler + 0.008, length, gap)
        ax.plot([a[0], b[0]], [a[1], b[1]], color="#697989", lw=0.8)
        tx, ty = xy(p, ruler + 0.075, length, gap)
        ax.text(tx, ty, f"{p // 1000} kb", ha="center", va="center", fontsize=8, color="#596979")
    for p in (0, length):
        a, b = xy(p, 0.85, length, gap), xy(p, ruler + 0.02, length, gap)
        ax.plot([a[0], b[0]], [a[1], b[1]], color="#9B594F", lw=1.1, zorder=4)
    first = xy(0, ruler + 0.095, length, gap)
    last = xy(length, ruler + 0.095, length, gap)
    ax.text(first[0] + 0.025, first[1], "1 bp", ha="left", va="center", fontsize=8, color="#945247")
    ax.text(last[0] - 0.025, last[1], f"{length:,} bp", ha="right", va="center", fontsize=8, color="#945247")

    # Selected product labels are predictions only and link to original locus tags.
    for feature in features:
        tag = feature.qualifiers["locus_tag"][0]
        if tag not in CALLOUTS:
            continue
        strand, lane = lanes[tag]
        rad = pos_base + lane * lane_spacing if strand == 1 else neg_base - lane * lane_spacing
        center = (int(feature.location.start) + int(feature.location.end)) / 2
        px, py = xy(center, rad, length, gap)
        tx, ty = xy(center, ruler + 0.24, length, gap)
        ax.annotate(CALLOUTS[tag], xy=(px, py), xytext=(tx, ty),
                    ha="left" if tx >= 0 else "right", va="center", fontsize=8,
                    color="#354554", arrowprops={"arrowstyle": "-", "lw": 0.65, "color": "#91A0AD"},
                    annotation_clip=False)

    ax.text(0, 0.20, "PA virus", ha="center", va="center", fontsize=17, fontweight="bold", color="#263747")
    ax.text(0, 0.08, f"{length:,} bp", ha="center", va="center", fontsize=14, color="#263747")
    ax.text(0, -0.05, f"{len(features)} predicted CDSs", ha="center", va="center", fontsize=10, color="#526577")
    ax.text(0, -0.16, f"GC {mean:.2f}%", ha="center", va="center", fontsize=10, color="#526577")
    ax.text(0, -0.28, "Topology unverified", ha="center", va="center", fontsize=9, color="#985444")

    fig.text(0.735, 0.846, "READING THE MAP", fontsize=9, fontweight="bold", color="#263747")
    fig.text(0.735, 0.807, "Outer lanes  ·  + strand\nInner lanes  ·  − strand\nArrowheads show predicted direction",
             fontsize=9, color="#526577", linespacing=1.75, va="top")
    fig.text(0.735, 0.708, f"Inner trace  ·  GC content\n{gc_window:,}-bp window / {gc_step:,}-bp step\nRadial range: {gc_lo:.0f}–{gc_hi:.0f}%\nDashed arc: mean {mean:.2f}%",
             fontsize=9, color="#526577", linespacing=1.7, va="top")
    fig.text(0.735, 0.585, "PHROG FUNCTIONAL CATEGORY", fontsize=9, fontweight="bold", color="#263747")
    handles = [Patch(facecolor=CATEGORY_COLORS[k], edgecolor="none", label=CATEGORY_LABELS[k])
               for k in CATEGORY_COLORS]
    handles.append(Patch(facecolor="#D58827", edgecolor="none", label="Word-highlighted interval"))
    fig.legend(handles=handles, loc="upper left", bbox_to_anchor=(0.728, 0.56),
               frameon=False, ncol=1, fontsize=8.8, handlelength=1.4, labelspacing=0.75)
    fig.text(0.735, 0.278, "Orange indicators locate highlighted\nsegments in the source document;\nthey are not unresolved N gaps.",
             fontsize=8.2, color="#607282", linespacing=1.5, va="top")
    fig.text(0.735, 0.194, "The break separates the provided\nsequence ends. Their connection\nand physical topology are unknown.",
             fontsize=8.4, color="#985444", linespacing=1.5, va="top")
    fig.text(0.045, 0.055, "Arrows and named products are automated predictions. No reorientation, circularization, or end-to-end joining was performed.",
             fontsize=8, color="#617181")
    return fig, {"query_length_bp": length, "query_cds_count": len(features),
                 "query_categories": dict(Counter(rows[f.qualifiers["locus_tag"][0]]["category"] for f in features)),
                 "same_strand_lane_count": lane_count, "gap_degrees": gap,
                 "gc_window_bp": gc_window, "gc_step_bp": gc_step, "gc_mean_percent": mean,
                 "gc_radial_range_percent": [gc_lo, gc_hi],
                 "gc_denominator": "A/C/G/T bases only; windows do not wrap across ends",
                 "word_highlight_intervals_1based_inclusive": highlights}


def main(argv=None):
    root = Path(__file__).resolve().parents[1]
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--query-gbk", type=Path, default=root / "results/PAvirus.gbk")
    parser.add_argument("--annotations-tsv", type=Path, default=root / "results/PAvirus_cds_final_merged_output.tsv")
    parser.add_argument("--highlights-json", type=Path, default=root / "data/extraction_metadata.json")
    parser.add_argument("--output-prefix", type=Path, default=root / "figures/PAvirus_preliminary_circular")
    parser.add_argument("--gc-window", type=int, default=1000)
    parser.add_argument("--gc-step", type=int, default=250)
    parser.add_argument("--gap-degrees", type=float, default=18.0, help="open gap between sequence ends; 8 to 60 degrees")
    parser.add_argument("--dpi", type=int, default=400)
    args = parser.parse_args(argv)
    if not 8 <= args.gap_degrees <= 60 or args.dpi < 72:
        parser.error("--gap-degrees must be between 8 and 60 and --dpi must be at least 72")
    try:
        query = read_record(args.query_gbk)
        rows = read_category_table(args.annotations_tsv)
        features = get_query_cds(query, rows)
        raw_meta = json.loads(args.highlights_json.read_text(encoding="utf-8"))
        digest = hashlib.sha256(str(query.seq).upper().encode("ascii")).hexdigest()
        if raw_meta.get("sequence_sha256") != digest:
            raise ValueError("Query GenBank sequence does not match extraction report SHA-256")
        highlights = raw_meta["green_highlight_intervals"]
        for start, end in highlights:
            if not 1 <= int(start) <= int(end) <= len(query.seq):
                raise ValueError("Invalid Word-highlight interval")
        fig, metadata = render(query, features, rows, highlights, args.gc_window, args.gc_step, args.gap_degrees)
    except (OSError, ValueError, KeyError) as err:
        parser.exit(1, f"Input or layout error: {err}\n")

    args.output_prefix.parent.mkdir(parents=True, exist_ok=True)
    for extension in ("png", "svg", "pdf"):
        target = args.output_prefix.with_suffix("." + extension)
        fig.savefig(target, dpi=args.dpi, facecolor="white")
        print(f"Wrote {target}")
    plt.close(fig)
    metadata.update({"query_id": query.id,
        "status": "preliminary coordinate display; sequence ends not joined; topology and completeness unverified",
        "coordinate_system": "Biopython 0-based half-open features; 1-based inclusive original Word highlights",
        "display_orientation": "increasing coordinates clockwise; no sequence rotation",
        "input_sha256": {name: sha256_file(path) for name, path in {
            "query_genbank": args.query_gbk, "annotations_tsv": args.annotations_tsv,
            "highlight_metadata": args.highlights_json}.items()},
        "software": {"python": sys.version.split()[0], "matplotlib": matplotlib.__version__,
                     "biopython": biopython_version, "dna_features_viewer": dfv_version}})
    path = args.output_prefix.with_suffix(".metadata.json")
    path.write_text(json.dumps(metadata, indent=2) + "\n", encoding="utf-8")
    print(f"Wrote {path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
