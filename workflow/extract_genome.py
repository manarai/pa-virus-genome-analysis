#!/usr/bin/env python3
"""Extract a genome sequence and green-highlight intervals from a DOCX."""

import argparse
import hashlib
import json
import sys
from collections import Counter
from pathlib import Path
from zipfile import BadZipFile, ZipFile
from xml.etree import ElementTree as ET

W_NS = "http://schemas.openxmlformats.org/wordprocessingml/2006/main"
W = "{" + W_NS + "}"
ALLOWED_BASES = frozenset("ACGT")


class ExtractionError(ValueError):
    """Raised when the DOCX does not have the expected unambiguous structure."""


def _local(tag):
    return tag.rsplit("}", 1)[-1]


def _read_document_xml(docx_path):
    try:
        with ZipFile(docx_path) as archive:
            try:
                data = archive.read("word/document.xml")
            except KeyError as exc:
                raise ExtractionError("DOCX is missing word/document.xml") from exc
    except (BadZipFile, OSError) as exc:
        raise ExtractionError(f"cannot read DOCX: {docx_path}") from exc
    try:
        return ET.fromstring(data)
    except ET.ParseError as exc:
        raise ExtractionError("word/document.xml is not valid XML") from exc


def _paragraph_runs(paragraph):
    """Return direct text runs, rejecting content that could hide/discard bases."""
    runs = []
    for child in list(paragraph):
        if child.tag != W + "r":
            raise ExtractionError(
                "sequence paragraph contains unexpected WordprocessingML content"
            )
        text_nodes = child.findall("./" + W + "t")
        if not text_nodes:
            # A run without text is harmless formatting only, but it is not a base.
            continue
        text = "".join(node.text or "" for node in text_nodes)
        if not text:
            continue
        if any(base not in ALLOWED_BASES for base in text):
            raise ExtractionError("sequence paragraph contains a non-ACGT character")
        highlight = child.find("./" + W + "rPr/" + W + "highlight")
        value = highlight.get(W + "val", "") if highlight is not None else ""
        runs.append((text, value.lower()))
    if not runs:
        raise ExtractionError("sequence paragraph has no text runs")
    return runs


def extract(docx_path):
    """Extract sequence and metadata from *docx_path*.

    Coordinates in ``green_highlight_intervals`` are 1-based and inclusive.
    """
    path = Path(docx_path)
    root = _read_document_xml(path)
    body = root.find("./" + W + "body")
    if body is None:
        raise ExtractionError("DOCX has no document body")

    candidates = []
    for child in list(body):
        if child.tag != W + "p":
            continue
        # Candidate detection uses only direct run text; malformed candidates are
        # still passed through strict parsing below rather than silently skipped.
        direct_text = "".join(
            (node.text or "")
            for run in list(child)
            if run.tag == W + "r"
            for node in run.findall("./" + W + "t")
        )
        if direct_text and not (set(direct_text) <= ALLOWED_BASES):
            continue
        if direct_text:
            candidates.append(child)

    if len(candidates) != 1:
        raise ExtractionError(
            f"expected exactly one all-ACGT body paragraph, found {len(candidates)}"
        )

    runs = _paragraph_runs(candidates[0])
    sequence = "".join(text for text, _ in runs)
    if not sequence or not (set(sequence) <= ALLOWED_BASES):
        raise ExtractionError("extracted sequence is empty or not all ACGT")

    intervals = []
    position = 1
    for text, highlight in runs:
        end = position + len(text) - 1
        if "green" in highlight:
            if intervals and intervals[-1][1] + 1 == position:
                intervals[-1][1] = end
            else:
                intervals.append([position, end])
        position = end + 1

    with path.open("rb") as handle:
        docx_sha256 = hashlib.sha256(handle.read()).hexdigest()
    counts = Counter(sequence)
    return {
        "docx_sha256": docx_sha256,
        "sequence_sha256": hashlib.sha256(sequence.encode("ascii")).hexdigest(),
        "length_nt": len(sequence),
        "base_counts": {base: counts[base] for base in "ACGT"},
        "green_highlight_intervals": intervals,
        "sequence": sequence,
    }


def fasta_text(sequence):
    lines = [">PA_virus_provisional"]
    lines.extend(sequence[start : start + 80] for start in range(0, len(sequence), 80))
    return "\n".join(lines) + "\n"


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", type=Path, help="input Word .docx file")
    parser.add_argument("--fasta", type=Path, required=True, help="output FASTA path")
    parser.add_argument("--report", type=Path, required=True, help="output JSON report path")
    args = parser.parse_args(argv)
    try:
        result = extract(args.input)
        args.fasta.write_text(fasta_text(result["sequence"]), encoding="ascii")
        report = {key: value for key, value in result.items() if key != "sequence"}
        args.report.write_text(
            json.dumps(report, indent=2, sort_keys=False) + "\n", encoding="utf-8"
        )
    except (ExtractionError, OSError) as exc:
        parser.error(str(exc))
    return 0


if __name__ == "__main__":
    sys.exit(main())
