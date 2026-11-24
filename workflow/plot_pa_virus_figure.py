#!/usr/bin/env python3
"""Draw a preliminary, two-panel PA-virus genome figure from real local data.

Panel A shows PHAROKKA CDS predictions by strand, their PHROG functional
categories, Word-document highlights, and sliding GC content. Panel B shows
PA-virus and L15 CDSs linked by *local BLASTN HSP spans*. HSP ribbons are not
base-by-base alignments and their percent identities are not genome-wide ANI.

GenBank feature coordinates are Biopython zero-based half-open; BLAST tabular
coordinates are one-based inclusive. The linear display does not establish
physical topology. This is not a curated or submission-ready annotation.

Run ``python workflow/plot_pa_virus_figure.py --help`` for all input options.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import sys
from collections import Counter
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import colors
from matplotlib.cm import ScalarMappable
from matplotlib.patches import Patch, Polygon
from Bio import SeqIO, __version__ as biopython_version
from dna_features_viewer import GraphicFeature, GraphicRecord, __version__ as dfv_version


CATEGORY_COLORS = {
    "unknown function": "#BFC7D1",
    "DNA, RNA and nucleotide metabolism": "#3C77AE",
    "head and packaging": "#1B968B",
    "tail": "#8964AB",
    "lysis": "#E39844",
    "moron, auxiliary metabolic gene and host takeover": "#C95C5C",
    "other": "#707D8D",
}
CATEGORY_LABELS = {
    "unknown function": "Unknown function",
    "DNA, RNA and nucleotide metabolism": "DNA/RNA metabolism",
    "head and packaging": "Head and packaging",
    "tail": "Tail",
    "lysis": "Lysis",
    "moron, auxiliary metabolic gene and host takeover": "Auxiliary / host takeover",
    "other": "Other",
}
# Labels refer to these actual PHAROKKA locus tags, not inferred annotations.
CALLOUTS = {
    "PAVTMP_CDS_0012": "DNA primase",
    "PAVTMP_CDS_0021": "Tail fiber",
    "PAVTMP_CDS_0036": "DNA polymerase",
    "PAVTMP_CDS_0063": "Toxin (predicted)",
    "PAVTMP_CDS_0090": "Portal protein",
    "PAVTMP_CDS_0099": "Virion RNA polymerase",
}


def read_record(path: Path):
    return SeqIO.read(str(path), "genbank")


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def read_category_table(path: Path):
    with path.open(newline="", encoding="utf-8") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        required = {"gene", "start", "stop", "strand", "category", "annot"}
        if not reader.fieldnames or not required.issubset(reader.fieldnames):
            raise ValueError(f"{path} must be the PHAROKKA merged CDS TSV")
        rows = list(reader)
    by_tag = {row["gene"]: row for row in rows}
    if len(by_tag) != len(rows):
        raise ValueError("Duplicate CDS locus tags in the annotation table")
    return by_tag


def get_query_cds(record, rows):
    cds = [f for f in record.features if f.type == "CDS"]
    found = set()
    for feature in cds:
        if feature.location is None or len(feature.location.parts) != 1:
            raise ValueError("Query CDS requires one supported contiguous location")
        tag = feature.qualifiers.get("locus_tag", [None])[0]
        if not tag or tag not in rows or tag in found:
            raise ValueError(f"Missing, duplicate or unmatched query locus tag: {tag}")
        found.add(tag)
        row = rows[tag]
        a, b = sorted((int(row["start"]), int(row["stop"])))
        strand = 1 if row["strand"] == "+" else -1 if row["strand"] == "-" else None
        if (int(feature.location.start), int(feature.location.end), feature.location.strand) != (a - 1, b, strand):
            raise ValueError(f"GenBank/TSV coordinates or strand disagree for {tag}")
        if row["category"] not in CATEGORY_COLORS:
            raise ValueError(f"Unknown PHROG category {row['category']!r} for {tag}")
    if found != set(rows):
        raise ValueError("The GenBank CDS IDs and annotation TSV IDs do not match")
    return cds


def read_hsps(path: Path, query_id: str, reference_id: str, qlen: int, slen: int, min_length: int):
    # Exact BLAST -outfmt 6 field order; each row is one HSP, not a global alignment.
    result = []
    with path.open(encoding="utf-8") as handle:
        for line_number, line in enumerate(handle, 1):
            if not line.strip() or line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) != 12:
                raise ValueError(f"{path}:{line_number}: expected 12 BLAST outfmt 6 fields")
            qid, sid = fields[:2]
            if (qid, sid) != (query_id, reference_id):
                raise ValueError(f"{path}:{line_number}: alignment IDs {qid!r}, {sid!r} do not match GenBank IDs")
            identity, length = float(fields[2]), int(fields[3])
            qstart, qend, sstart, send = map(int, fields[6:10])
            if not (0 <= identity <= 100 and length > 0 and
                    1 <= qstart <= qlen and 1 <= qend <= qlen and
                    1 <= sstart <= slen and 1 <= send <= slen):
                raise ValueError(f"{path}:{line_number}: invalid identity, length or coordinates")
            if length >= min_length:
                result.append({"identity": identity, "length": length,
                    "qstart": qstart, "qend": qend, "sstart": sstart, "send": send,
                    "evalue": fields[10], "bitscore": float(fields[11])})
    if not result:
        raise ValueError(f"No BLAST HSPs meet --min-hsp-bp={min_length}; nothing can be drawn")
    return result


def interval_edges(start: int, end: int):
    """BLAST 1-based inclusive endpoints -> oriented viewer boundary positions."""
    if start <= end:
        return start - 1.5, end - 0.5
    return start - 0.5, end - 1.5


def gc_windows(sequence: str, window: int, step: int):
    sequence = sequence.upper()
    if window < 1 or window > len(sequence) or step < 1:
        raise ValueError("GC window must be 1..sequence length and step must be positive")
    xs, values = [], []
    for start in range(0, len(sequence) - window + 1, step):
        seq = sequence[start:start + window]
        known = sum(seq.count(base) for base in "ACGT")
        value = 100 * (seq.count("G") + seq.count("C")) / known if known else math.nan
        xs.append(start + (window - 1) / 2)
        values.append(value)
    return xs, values


def assign_lanes(features):
    """Greedily put same-strand overlapping CDSs into separate local lanes."""
    lane_ends = {1: [], -1: []}
    result = {}
    for feature in sorted(features, key=lambda f: (int(f.location.start), int(f.location.end))):
        strand = feature.location.strand
        if strand not in (1, -1):
            raise ValueError("Query CDS must have + or - strand")
        start, end = int(feature.location.start), int(feature.location.end)
        ends = lane_ends[strand]
        for lane, last_end in enumerate(ends):
            if last_end <= start:
                ends[lane] = end
                break
        else:
            lane = len(ends)
            ends.append(end)
        result[feature.qualifiers["locus_tag"][0]] = (strand, lane)
    return result, max((len(v) for v in lane_ends.values()), default=1)


def graphic_feature(feature, color, thickness=8):
    return GraphicFeature(start=int(feature.location.start), end=int(feature.location.end),
        strand=feature.location.strand or 0, color=color, thickness=thickness,
        linecolor="white", linewidth=0.25, label=None)


def style_axis(ax):
    for spine in ("top", "right", "left"):
        ax.spines[spine].set_visible(False)
    ax.spines["bottom"].set_color("#85919F")
    ax.tick_params(axis="x", colors="#4B5664", labelsize=8, length=3)
    ax.tick_params(axis="y", colors="#4B5664", labelsize=8, length=0)


def set_kb_ticks(ax, maximum):
    ticks = list(range(0, maximum + 1, 10000))
    ax.set_xticks([t - 0.5 for t in ticks])
    ax.set_xticklabels([str(t // 1000) for t in ticks])


def plot_query_map(ax, record, features, rows, highlights):
    length = len(record.seq)
    ax.set_xlim(-0.5, length - 0.5)
    lanes, number_lanes = assign_lanes(features)
    spacing = 0.42
    track_max = 0.42 + spacing * max(number_lanes - 1, 0)
    ax.set_ylim(-track_max - 0.45, track_max + 1.05)
    graphic = GraphicRecord(sequence_length=length, features=[], feature_level_height=1)
    for y in (0.42, -0.42):
        ax.plot([-0.5, length - 0.5], [y, y], color="#DFE4EA", lw=0.55, zorder=-3)
    for left, right in highlights:
        # The span is the Word-highlighted interval, not an unresolved N gap.
        ax.axvspan(left - 1.5, right - 0.5, facecolor="#EDB76B", alpha=0.55, lw=0, zorder=-2)
        ax.vlines((left + right) / 2 - 1, -track_max - 0.28, -track_max - 0.12,
                  colors="#CF7D1D", linewidth=1.2, zorder=3)
    for feature in features:
        tag = feature.qualifiers["locus_tag"][0]
        strand, lane = lanes[tag]
        y = strand * (0.42 + spacing * lane)
        graphic.plot_feature(ax, graphic_feature(feature, CATEGORY_COLORS[rows[tag]["category"]], 8), y)
    # These selected labels are provisional product predictions; all 99 CDSs are drawn.
    for feature in features:
        tag = feature.qualifiers["locus_tag"][0]
        if tag not in CALLOUTS:
            continue
        strand, lane = lanes[tag]
        y = strand * (0.42 + spacing * lane)
        center = (int(feature.location.start) + int(feature.location.end) - 1) / 2
        ax.annotate(CALLOUTS[tag], xy=(center, y), xytext=(center, track_max + 0.78),
                    ha="center", va="bottom", fontsize=7, color="#344151",
                    arrowprops={"arrowstyle": "-", "lw": 0.55, "color": "#8B97A4"},
                    annotation_clip=True)
    ax.text(-0.016, 0.42, "+", transform=ax.get_yaxis_transform(), ha="right", va="center", fontsize=9)
    ax.text(-0.016, -0.42, "−", transform=ax.get_yaxis_transform(), ha="right", va="center", fontsize=9)
    ax.set_yticks([])
    ax.set_xticks([])
    for spine in ax.spines.values():
        spine.set_visible(False)


def plot_gc(ax, record, window, step):
    seq = str(record.seq).upper()
    xs, values = gc_windows(seq, window, step)
    known = sum(seq.count(base) for base in "ACGT")
    if not known:
        raise ValueError("Query sequence has no A/C/G/T bases")
    mean = 100 * (seq.count("G") + seq.count("C")) / known
    ax.plot(xs, values, color="#346FA4", lw=1.0)
    ax.axhline(mean, color="#8D9EAF", ls="--", lw=0.7)
    ax.set_xlim(-0.5, len(seq) - 0.5)
    finite = [v for v in values if math.isfinite(v)]
    if finite:
        bottom, top = max(0, min(finite) - 3), min(100, max(finite) + 3)
        if bottom == top:
            bottom, top = max(0, bottom - 1), min(100, top + 1)
        ax.set_ylim(bottom, top)
    ax.set_ylabel("GC (%)", fontsize=8)
    ax.set_xlabel("PA-virus sequence coordinate (kb)", fontsize=8)
    set_kb_ticks(ax, len(seq))
    style_axis(ax)
    return mean


def plot_reference_cds(graphic, ax, reference, y):
    count = 0
    for feature in reference.features:
        if feature.type != "CDS" or feature.location is None:
            continue
        count += 1
        # Joined CDS parts remain separate; only the biological last part has an arrowhead.
        parts = feature.location.parts
        for index, part in enumerate(parts):
            if part.ref is not None:
                raise ValueError("Remote GenBank feature location is not supported")
            strand = part.strand or 0
            if index != len(parts) - 1:
                strand = 0
            gf = GraphicFeature(start=int(part.start), end=int(part.end), strand=strand,
                color="#8B99A9", thickness=8, linecolor="white", linewidth=0.25, label=None)
            graphic.plot_feature(ax, gf, y)
    return count


def plot_comparison(ax, query, reference, query_cds, rows, hsps, min_hsp):
    maximum = max(len(query.seq), len(reference.seq))
    ax.set_xlim(-0.5, maximum - 0.5)
    ax.set_ylim(-1.25, 1.25)
    top, bottom = 0.83, -0.83
    for y, length in ((top, len(query.seq)), (bottom, len(reference.seq))):
        ax.plot([-0.5, length - 0.5], [y, y], color="#BCC5CF", lw=1, zorder=-2)
    # Grey values encode each HSP's own pident. Sloping or crossed ribbons
    # depict endpoint correspondence; they do not show alignment indel paths.
    cmap = colors.LinearSegmentedColormap.from_list("alignment_identity", ["#F1F3F5", "#8A929A"])
    norm = colors.Normalize(vmin=0, vmax=100, clip=True)
    for hsp in sorted(hsps, key=lambda x: x["length"], reverse=True):
        qa, qb = interval_edges(hsp["qstart"], hsp["qend"])
        sa, sb = interval_edges(hsp["sstart"], hsp["send"])
        poly = Polygon([(qa, top - 0.10), (qb, top - 0.10),
                        (sb, bottom + 0.10), (sa, bottom + 0.10)],
                       closed=True, facecolor=cmap(norm(hsp["identity"])),
                       edgecolor="#FFFFFF", linewidth=0.4, zorder=-1)
        ax.add_patch(poly)
    record_q = GraphicRecord(sequence_length=len(query.seq), features=[], feature_level_height=1)
    for feature in query_cds:
        tag = feature.qualifiers["locus_tag"][0]
        record_q.plot_feature(ax, graphic_feature(feature, CATEGORY_COLORS[rows[tag]["category"]], 8), top)
    record_r = GraphicRecord(sequence_length=len(reference.seq), features=[], feature_level_height=1)
    ref_count = plot_reference_cds(record_r, ax, reference, bottom)
    ax.text(-0.014, top, f"PA virus\n{len(query.seq):,} bp", transform=ax.get_yaxis_transform(),
            ha="right", va="center", fontsize=8, color="#344151")
    ax.text(-0.014, bottom, f"L15 {reference.id}\n{len(reference.seq):,} bp", transform=ax.get_yaxis_transform(),
            ha="right", va="center", fontsize=8, color="#344151")
    ax.set_yticks([])
    set_kb_ticks(ax, maximum)
    ax.set_xlabel("Sequence coordinate (kb); original orientation for each genome", fontsize=8)
    style_axis(ax)
    identities = [hsp["identity"] for hsp in hsps]
    identity_range = f"{min(identities):.3f}–{max(identities):.3f}%" if len(hsps) > 1 else f"{identities[0]:.3f}%"
    ax.text(1, 1.03, f"{len(hsps)} BLASTN HSP(s) ≥ {min_hsp:,} alignment columns; per-HSP identity {identity_range}",
            transform=ax.transAxes, ha="right", va="bottom", fontsize=7.5, color="#596676")
    return cmap, norm, ref_count


def main(argv=None):
    root = Path(__file__).resolve().parents[1]
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--query-gbk", type=Path, default=root / "results/PAvirus.gbk")
    parser.add_argument("--annotations-tsv", type=Path, default=root / "results/PAvirus_cds_final_merged_output.tsv")
    parser.add_argument("--reference-gbk", type=Path, default=root / "data/reference_Pseudomonas_phage_L15_OQ992559.1.gbk")
    parser.add_argument("--alignment-tsv", type=Path, default=root / "analysis/PAvirus_vs_L15_blastn.tsv")
    parser.add_argument("--highlights-json", type=Path, default=root / "data/extraction_metadata.json")
    parser.add_argument("--output-prefix", type=Path, default=root / "figures/PAvirus_preliminary_genome")
    parser.add_argument("--min-hsp-bp", type=int, default=1000, help="minimum HSP alignment length in columns, including gaps (default: 1000)")
    parser.add_argument("--gc-window", type=int, default=1000)
    parser.add_argument("--gc-step", type=int, default=250)
    parser.add_argument("--dpi", type=int, default=400)
    args = parser.parse_args(argv)
    if args.min_hsp_bp < 1 or args.dpi < 72:
        parser.error("--min-hsp-bp must be positive and --dpi must be at least 72")

    try:
        query = read_record(args.query_gbk)
        reference = read_record(args.reference_gbk)
        rows = read_category_table(args.annotations_tsv)
        query_cds = get_query_cds(query, rows)
        raw_meta = json.loads(args.highlights_json.read_text(encoding="utf-8"))
        expected_sha = raw_meta.get("sequence_sha256")
        actual_sha = hashlib.sha256(str(query.seq).upper().encode("ascii")).hexdigest()
        if expected_sha != actual_sha:
            raise ValueError("Query GenBank sequence does not match the extraction report SHA-256")
        highlights = raw_meta["green_highlight_intervals"]
        for start, end in highlights:
            if not 1 <= int(start) <= int(end) <= len(query.seq):
                raise ValueError("Invalid Word-highlight interval")
        hsps = read_hsps(args.alignment_tsv, query.id, reference.id,
                         len(query.seq), len(reference.seq), args.min_hsp_bp)
    except (OSError, ValueError, KeyError) as err:
        parser.exit(1, f"Input error: {err}\n")

    plt.rcParams.update({"font.family": "DejaVu Sans", "pdf.fonttype": 42,
                         "ps.fonttype": 42, "svg.fonttype": "none", "savefig.facecolor": "white"})
    fig = plt.figure(figsize=(14.5, 8.8), facecolor="white")
    fig.text(0.035, 0.972, "PA-virus genome and reference comparison", fontsize=16,
             fontweight="bold", color="#273747", va="top")
    fig.text(0.035, 0.938, "PRELIMINARY • automated predictions; genome topology and completeness unverified",
             fontsize=9, color="#8D4D43", va="top")
    fig.text(0.035, 0.893, "A", fontsize=13, fontweight="bold", color="#253949")
    fig.text(0.064, 0.893, "Predicted genome organization", fontsize=11, fontweight="bold", color="#253949")

    ax_map = fig.add_axes([0.11, 0.697, 0.855, 0.17])
    plot_query_map(ax_map, query, query_cds, rows, highlights)
    ax_gc = fig.add_axes([0.11, 0.595, 0.855, 0.066])
    mean_gc = plot_gc(ax_gc, query, args.gc_window, args.gc_step)
    ax_gc.text(1, 1.12, f"{args.gc_window:,}-bp window; {args.gc_step:,}-bp step; mean {mean_gc:.2f}%",
               transform=ax_gc.transAxes, ha="right", va="bottom", fontsize=7.5, color="#596676")

    fig.text(0.035, 0.505, "B", fontsize=13, fontweight="bold", color="#253949")
    fig.text(0.064, 0.505, "Local nucleotide alignment against Pseudomonas phage L15", fontsize=11,
             fontweight="bold", color="#253949")
    ax_compare = fig.add_axes([0.11, 0.241, 0.855, 0.230])
    cmap, norm, ref_count = plot_comparison(ax_compare, query, reference, query_cds, rows, hsps, args.min_hsp_bp)
    cax = fig.add_axes([0.42, 0.174, 0.28, 0.016])
    cbar = fig.colorbar(ScalarMappable(norm=norm, cmap=cmap), cax=cax, orientation="horizontal")
    cbar.set_ticks([0, 25, 50, 75, 100])
    cbar.ax.tick_params(labelsize=7, length=2)
    cbar.outline.set_visible(False)
    cbar.set_label("Identity per BLASTN HSP (%)", fontsize=8, labelpad=2)

    handles = [Patch(facecolor=CATEGORY_COLORS[k], edgecolor="none", label=CATEGORY_LABELS[k])
               for k in CATEGORY_COLORS]
    handles.append(Patch(facecolor="#EDB76B", edgecolor="none", label="Word-highlighted interval"))
    fig.legend(handles=handles, loc="lower center", bbox_to_anchor=(0.5, 0.065), ncol=4,
               frameon=False, fontsize=7.8, columnspacing=1.7, handlelength=1.3)
    fig.text(0.035, 0.028, "Arrows are predicted CDSs; grey reference CDSs use the public L15 annotation. "
             "Ribbons show BLAST HSP spans, not per-base correspondence or genome-wide identity. "
             "Linear layout does not establish topology.", fontsize=7.4, color="#596676")

    args.output_prefix.parent.mkdir(parents=True, exist_ok=True)
    for extension in ("png", "svg", "pdf"):
        target = args.output_prefix.with_suffix("." + extension)
        fig.savefig(target, dpi=args.dpi, facecolor="white")
        print(f"Wrote {target}")
    plt.close(fig)
    metadata = {
        "status": "preliminary automated annotations; topology and genome completeness unverified",
        "query_id": query.id, "query_length_bp": len(query.seq), "query_cds_count": len(query_cds),
        "query_categories": dict(Counter(rows[f.qualifiers["locus_tag"][0]]["category"] for f in query_cds)),
        "reference_id": reference.id, "reference_length_bp": len(reference.seq), "reference_cds_count": ref_count,
        "hsp_count_shown": len(hsps), "hsp_minimum_alignment_columns": args.min_hsp_bp,
        "hsp_identity_range_percent": [min(x["identity"] for x in hsps), max(x["identity"] for x in hsps)],
        "hsp_interpretation": "BLASTN local HSP spans; identities are per HSP, not genome-wide ANI",
        "gc_window_bp": args.gc_window, "gc_step_bp": args.gc_step,
        "gc_denominator": "A/C/G/T bases only", "gc_mean_percent": mean_gc,
        "highlight_coordinates": "1-based inclusive original Word sequence",
        "highlight_intervals": highlights,
        "input_sha256": {name: sha256_file(path) for name, path in {
            "query_genbank": args.query_gbk, "annotations_tsv": args.annotations_tsv,
            "reference_genbank": args.reference_gbk, "alignment_tsv": args.alignment_tsv,
            "highlight_metadata": args.highlights_json}.items()},
        "software": {"python": sys.version.split()[0], "matplotlib": matplotlib.__version__,
                     "biopython": biopython_version, "dna_features_viewer": dfv_version},
    }
    metadata_path = args.output_prefix.with_suffix(".metadata.json")
    metadata_path.write_text(json.dumps(metadata, indent=2) + "\n", encoding="utf-8")
    print(f"Wrote {metadata_path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
