#!/usr/bin/env python3
"""Validate local L15 BLAST HSPs and derive inclusive, deduplicated coverage."""
import argparse
import collections
import csv
import hashlib
import json
import math
import os
import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
FIELDS = ('qseqid sseqid pident length mismatch gapopen qstart qend sstart send '
          'evalue bitscore nident gaps qlen slen sstrand btop qseq sseq').split()
COLUMNS = ('qseqid sseqid pident length mismatch gapopen qstart qend sstart send '
           'evalue bitscore nident gaps qlen slen sstrand query_gap_bases '
           'subject_gap_bases identity_percent_unrounded').split()
NUCLEOTIDES = set('ACGTRYSWKMBDHVN')
COMPLEMENT = str.maketrans('ACGTRYSWKMBDHVN', 'TGCAYRSWMKVHDBN')


def require(condition, message):
    if not condition:
        raise ValueError(message)


def sha256(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def fasta(path):
    headers, seqs = [], []
    for line in path.read_text().splitlines():
        if line.startswith('>'):
            headers.append(line[1:])
            seqs.append([])
        elif seqs:
            seqs[-1].append(''.join(line.split()))
        else:
            require(not line.strip(), f'Non-header before sequence in {path}')
    require(len(headers) == 1 and headers[0].split(),
            f'Expected exactly one named FASTA record in {path}')
    seq = ''.join(seqs[0]).upper()
    require(bool(seq) and set(seq) <= NUCLEOTIDES,
            f'Empty or invalid nucleotide sequence in {path}')
    return headers[0], seq


def subseq(seq, start, end):
    require(1 <= start <= len(seq) and 1 <= end <= len(seq),
            f'Coordinate {start}..{end} is outside a sequence of length {len(seq)}')
    segment = seq[min(start, end) - 1:max(start, end)]
    return segment if start <= end else segment.translate(COMPLEMENT)[::-1]


def union_details(intervals):
    intervals = sorted((min(a, b), max(a, b)) for a, b in intervals)
    merged = []
    for lo, hi in intervals:
        if merged and lo <= merged[-1][1] + 1:
            merged[-1][1] = max(hi, merged[-1][1])
        else:
            merged.append([lo, hi])
    union = sum(hi - lo + 1 for lo, hi in merged)
    raw = sum(hi - lo + 1 for lo, hi in intervals)
    overlaps = []
    for i, (a, b) in enumerate(intervals):
        for c, d in intervals[i + 1:]:
            if c <= b:
                overlaps.append([max(a, c), min(b, d)])
    return {'merged_intervals_1based_inclusive': merged, 'covered_bases': union,
            'sum_of_hsp_interval_lengths': raw, 'redundant_interval_base_count': raw - union,
            'pairwise_overlap_intervals_1based_inclusive': overlaps}


def validate_btop(btop, qa, sa):
    """Check every BTOP match run and mismatch/gap pair against aligned strings."""
    btop = btop.upper()
    i = pos = 0
    while i < len(btop):
        if btop[i].isdigit():
            end = i + 1
            while end < len(btop) and btop[end].isdigit():
                end += 1
            count = int(btop[i:end])
            require(pos + count <= len(qa), 'BTOP match run exceeds alignment')
            require(all(a == b and a != '-' for a, b in
                        zip(qa[pos:pos + count], sa[pos:pos + count])),
                    'BTOP match run differs from gapped sequences')
            pos += count
            i = end
        else:
            require(i + 1 < len(btop) and pos < len(qa), 'Incomplete BTOP pair')
            pair = btop[i:i + 2]
            require(pair == qa[pos] + sa[pos] and pair[0] != pair[1],
                    'BTOP mismatch/gap pair differs from gapped sequences')
            pos += 1
            i += 2
    require(pos == len(qa), 'BTOP does not cover the full alignment')


def analyze(directory, query_path, reference_path, genbank_path):
    qh, query = fasta(query_path)
    rh, reference = fasta(reference_path)
    gb = genbank_path.read_text()
    version = re.search(r'^VERSION\s+(\S+)', gb, re.M)
    locus = re.search(r'^LOCUS\s+\S+\s+(\d+)\s+bp', gb, re.M)
    origin = re.search(r'^ORIGIN\s*\n(.*?)^//\s*$', gb, re.M | re.S)
    require(version and locus and origin, 'Missing GenBank VERSION, LOCUS length, or ORIGIN')
    gb_seq = ''.join(re.findall(r'[A-Za-z]+', origin.group(1))).upper()
    require(version.group(1) == 'OQ992559.1' == rh.split()[0],
            'GenBank and reference FASTA must identify OQ992559.1')
    require(int(locus.group(1)) == len(reference) == len(gb_seq),
            'GenBank LOCUS, ORIGIN and FASTA lengths differ')
    require(gb_seq == reference, 'Reference FASTA and GenBank ORIGIN differ')

    hsps = []
    standard_rows = []
    query_paired_positions = set()
    reference_paired_positions = set()
    extended_path = directory / 'blastn.extended.tsv'
    with extended_path.open(newline='') as handle:
        for line_number, row in enumerate(csv.reader(handle, delimiter='\t'), 1):
            require(len(row) == len(FIELDS),
                    f'{extended_path}:{line_number}: expected {len(FIELDS)} columns, got {len(row)}')
            standard_rows.append(row[:12])
            h = dict(zip(FIELDS, row))
            for key in ('length', 'mismatch', 'gapopen', 'qstart', 'qend', 'sstart',
                        'send', 'nident', 'gaps', 'qlen', 'slen'):
                h[key] = int(h[key])
            h['pident'] = float(h['pident'])
            for key in ('pident', 'evalue', 'bitscore'):
                value = float(h[key])
                require(math.isfinite(value) and value >= 0,
                        f'{extended_path}:{line_number}: invalid {key}')
            qa, sa = h['qseq'].upper(), h['sseq'].upper()
            require(h['qseqid'] == qh.split()[0] and h['sseqid'] == rh.split()[0],
                    f'{extended_path}:{line_number}: FASTA sequence IDs do not match')
            require(h['qlen'] == len(query) and h['slen'] == len(reference),
                    f'{extended_path}:{line_number}: FASTA sequence lengths do not match')
            require(h['length'] > 0 and len(qa) == len(sa) == h['length'],
                    f'{extended_path}:{line_number}: alignment column counts differ')
            require(not any(a == b == '-' for a, b in zip(qa, sa)),
                    f'{extended_path}:{line_number}: double-gap alignment column')
            require(qa.replace('-', '') == subseq(query, h['qstart'], h['qend']),
                    f'{extended_path}:{line_number}: aligned query does not match query FASTA')
            require(sa.replace('-', '') == subseq(reference, h['sstart'], h['send']),
                    f'{extended_path}:{line_number}: aligned subject does not match reference FASTA')
            validate_btop(h['btop'], qa, sa)
            identical = sum(a == b and a != '-' for a, b in zip(qa, sa))
            mismatches = sum(a != b and a != '-' and b != '-' for a, b in zip(qa, sa))
            gaps = qa.count('-') + sa.count('-')
            gapopens = (sum(c == '-' and (i == 0 or qa[i - 1] != '-') for i, c in enumerate(qa)) +
                        sum(c == '-' and (i == 0 or sa[i - 1] != '-') for i, c in enumerate(sa)))
            require((identical, mismatches, gaps, gapopens) ==
                    (h['nident'], h['mismatch'], h['gaps'], h['gapopen']),
                    f'{extended_path}:{line_number}: identity/mismatch/gap counts differ')
            require(abs(100 * identical / h['length'] - h['pident']) < 0.00051,
                    f'{extended_path}:{line_number}: percent identity differs')
            require(h['sstrand'] == ('plus' if h['sstart'] <= h['send'] else 'minus'),
                    f'{extended_path}:{line_number}: subject strand differs')
            qpos, spos = h['qstart'], h['sstart']
            qstep = 1 if h['qstart'] <= h['qend'] else -1
            sstep = 1 if h['sstart'] <= h['send'] else -1
            for qbase, sbase in zip(qa, sa):
                if qbase != '-' and sbase != '-':
                    query_paired_positions.add(qpos)
                    reference_paired_positions.add(spos)
                if qbase != '-':
                    qpos += qstep
                if sbase != '-':
                    spos += sstep
            require(qpos == h['qend'] + qstep and spos == h['send'] + sstep,
                    f'{extended_path}:{line_number}: alignment endpoints differ')
            h['identity_percent_unrounded'] = 100 * identical / h['length']
            h['query_gap_bases'] = qa.count('-')
            h['subject_gap_bases'] = sa.count('-')
            del h['qseq'], h['sseq'], h['btop']
            hsps.append(h)
    require(bool(hsps), 'No HSPs found')
    standard_path = directory / 'blastn.outfmt6.tsv'
    if standard_path.exists():
        with standard_path.open(newline='') as handle:
            require(list(csv.reader(handle, delimiter='\t')) == standard_rows,
                    'Standard outfmt6 file is not the first 12 columns of the extended output')

    qc = union_details([(h['qstart'], h['qend']) for h in hsps])
    qc['sequence_length'] = len(query)
    qc['coverage_percent'] = 100 * qc['covered_bases'] / len(query)
    qc['paired_to_reference_nucleotide_bases'] = len(query_paired_positions)
    qc['paired_to_reference_nucleotide_percent'] = 100 * len(query_paired_positions) / len(query)
    sc = union_details([(h['sstart'], h['send']) for h in hsps])
    sc['sequence_length'] = len(reference)
    sc['coverage_percent'] = 100 * sc['covered_bases'] / len(reference)
    sc['paired_to_query_nucleotide_bases'] = len(reference_paired_positions)
    sc['paired_to_query_nucleotide_percent'] = 100 * len(reference_paired_positions) / len(reference)
    total_id = sum(h['nident'] for h in hsps)
    total_cols = sum(h['length'] for h in hsps)
    result = {
        'query': {'path': str(query_path), 'header': qh, 'length_bp': len(query),
                  'file_sha256': sha256(query_path),
                  'normalized_sequence_sha256': hashlib.sha256(query.encode()).hexdigest(),
                  'base_counts': dict(sorted(collections.Counter(query).items()))},
        'reference': {'fasta_path': str(reference_path), 'genbank_path': str(genbank_path),
                      'header': rh, 'genbank_version': version.group(1), 'length_bp': len(reference),
                      'fasta_file_sha256': sha256(reference_path), 'genbank_file_sha256': sha256(genbank_path),
                      'normalized_sequence_sha256': hashlib.sha256(reference.encode()).hexdigest(),
                      'fasta_equals_genbank_origin': True,
                      'base_counts': dict(sorted(collections.Counter(reference).items()))},
        'hsp_count': len(hsps), 'hsps': hsps, 'query_coverage': qc, 'reference_coverage': sc,
        'combined_hsp_alignment_column_identity': {
            'identical_columns': total_id, 'all_alignment_columns': total_cols,
            'percent': 100 * total_id / total_cols,
            'caveat': 'HSP-column-weighted, not ANI; HSP overlap may duplicate query or reference positions.'},
        'validation': 'Each BLAST gapped sequence reproduces the source FASTA segment, with matching identity, mismatches, gap bases, gap opens, strand and reported lengths.'
    }
    (directory / 'alignment_summary.json').write_text(json.dumps(result, indent=2) + '\n')
    with (directory / 'figure_alignment_blocks.tsv').open('w', newline='') as handle:
        writer = csv.DictWriter(handle, fieldnames=COLUMNS, delimiter='\t', lineterminator='\n', extrasaction='ignore')
        writer.writeheader()
        writer.writerows(hsps)
    print(json.dumps({k: result[k] for k in ['hsp_count', 'query_coverage', 'reference_coverage',
                                             'combined_hsp_alignment_column_identity']}, indent=2))
    for h in hsps:
        print('HSP', h['qstart'], h['qend'], h['sstart'], h['send'], 'identity',
              h['identity_percent_unrounded'], 'mismatch', h['mismatch'], 'gaps', h['gaps'],
              'query_gaps', h['query_gap_bases'], 'subject_gaps', h['subject_gap_bases'])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('alignment_dir', nargs='?', type=Path, default=ROOT / 'work/l15_alignment',
                        help='directory containing blastn.extended.tsv (default: repo/work/l15_alignment)')
    parser.add_argument('--query', type=Path, default=ROOT / 'data/PA_virus_provisional.fasta',
                        help='query FASTA (default: repo/data/PA_virus_provisional.fasta)')
    parser.add_argument('--reference-fasta', type=Path,
                        default=ROOT / 'data/reference_Pseudomonas_phage_L15_OQ992559.1.fasta')
    parser.add_argument('--reference-gbk', type=Path,
                        default=ROOT / 'data/reference_Pseudomonas_phage_L15_OQ992559.1.gbk')
    args = parser.parse_args()
    # Outputs include query-derived statistics; newly created files are private by default.
    os.umask(0o077)
    try:
        analyze(args.alignment_dir.resolve(), args.query.resolve(), args.reference_fasta.resolve(),
                args.reference_gbk.resolve())
    except (OSError, ValueError, csv.Error) as exc:
        sys.exit(f'Validation failed: {exc}')


if __name__ == '__main__':
    main()
