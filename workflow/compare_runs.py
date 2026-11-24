#!/usr/bin/env python3
"""Compare two PHAROKKA runs without assuming logs or timestamps are identical."""
import argparse
import csv
import hashlib
import json
from pathlib import Path
from Bio import SeqIO

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument('--baseline', type=Path, required=True)
parser.add_argument('--replicate', type=Path, required=True)
parser.add_argument('--report', type=Path, required=True)
args = parser.parse_args()

files = ['PAvirus.gbk', 'PAvirus.gff', 'PAvirus.tbl', 'PAvirus_cds_final_merged_output.tsv',
         'PAvirus_cds_functions.tsv', 'PAvirus_length_gc_cds_density.tsv',
         'PAvirus_top_hits_mash_inphared.tsv', 'phanotate.faa', 'phanotate.ffn',
         'top_hits_card.tsv', 'top_hits_vfdb.tsv']
def digest(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()
byte_checks = {}
for name in files:
    a, b = args.baseline / name, args.replicate / name
    if not a.is_file() or not b.is_file():
        raise SystemExit(f'Missing comparison input: {name}')
    byte_checks[name] = {'baseline_sha256': digest(a), 'replicate_sha256': digest(b),
                         'byte_identical': digest(a) == digest(b)}

def read_rows(directory):
    with (directory / 'PAvirus_cds_final_merged_output.tsv').open(newline='') as f:
        return {r['gene']: r for r in csv.DictReader(f, delimiter='\t')}

a, b = read_rows(args.baseline), read_rows(args.replicate)
fields = ['start', 'stop', 'strand', 'phrog', 'annot', 'category', 'mmseqs_phrog',
          'mmseqs_seqIdentity', 'mmseqs_eVal', 'pyhmmer_phrog', 'pyhmmer_evalue',
          'vfdb_hit', 'CARD_hit', 'transl_table']
changes = []
for gene in sorted(a.keys() | b.keys()):
    if gene not in a or gene not in b:
        changes.append({'gene': gene, 'reason': 'missing in one output'})
        continue
    for key in fields:
        if a[gene][key] != b[gene][key]:
            changes.append({'gene': gene, 'field': key, 'baseline': a[gene][key], 'replicate': b[gene][key]})

def record_summary(path):
    r = SeqIO.read(path, 'genbank')
    features = {f.qualifiers.get('locus_tag', [''])[0]: {
        'location': str(f.location), 'product': f.qualifiers.get('product', [''])[0],
        'translation': f.qualifiers.get('translation', [''])[0]}
        for f in r.features if f.type == 'CDS'}
    return str(r.seq).upper(), features
seq_a, features_a = record_summary(args.baseline / 'PAvirus.gbk')
seq_b, features_b = record_summary(args.replicate / 'PAvirus.gbk')
result = {'baseline_cds_count': len(a), 'replicate_cds_count': len(b),
          'sequences_equal': seq_a == seq_b, 'genbank_cds_features_equal': features_a == features_b,
          'compared_tsv_fields': fields, 'tsv_differences': changes,
          'selected_file_hashes': byte_checks,
          'note': 'Same-software repeatability is not independent biological validation.'}
args.report.parent.mkdir(parents=True, exist_ok=True)
args.report.write_text(json.dumps(result, indent=2) + '\n')
print(json.dumps(result, indent=2))
if not result['sequences_equal'] or not result['genbank_cds_features_equal'] or changes:
    raise SystemExit('Replay biological outputs differ; inspect the report')
