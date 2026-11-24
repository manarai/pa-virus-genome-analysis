#!/usr/bin/env python3
"""Verify committed input, raw output integrity, and cross-file CDS coordinates."""
from collections import Counter
from hashlib import sha256
from pathlib import Path
import csv
import sys
from urllib.parse import unquote
from zipfile import ZipFile
import xml.etree.ElementTree as ET

ROOT = Path(__file__).resolve().parent.parent
EXPECTED_SEQ_SHA = '140b7a34a40d53ff81ac90afd81acea74f1053fdb5db36538160511e7a146fe4'
EXPECTED_DOC_SHA = '02c28bdf3284fac029a8644edb7c95551d73db706d8784835a644d9af4790340'

def require(test, description):
    if not test:
        raise SystemExit('FAIL: ' + description)
    print('PASS:', description)

manifest = ROOT / 'provenance' / 'artifact_sha256.tsv'
if manifest.is_file():
    for record in csv.DictReader(manifest.open(newline=''), delimiter='\t'):
        path = (ROOT / record['path']).resolve()
        require(ROOT in path.parents and path.is_file(), f"manifest file exists: {record['path']}")
        require(sha256(path.read_bytes()).hexdigest() == record['sha256'], f"SHA-256: {record['path']}")
else:
    print('NOTE: artifact manifest not present; checking biological artifacts directly.')

doc = ROOT / 'data' / 'original_gap_filled_genome.docx'
fasta = ROOT / 'data' / 'PA_virus_provisional.fasta'
require(sha256(doc.read_bytes()).hexdigest() == EXPECTED_DOC_SHA, 'original DOCX SHA-256')
lines = fasta.read_text().splitlines()
require(lines[0] == '>PA_virus_provisional', 'expected input FASTA identifier')
sequence = ''.join(lines[1:]).upper()
require(len(sequence) == 71984 and set(sequence) <= set('ACGT'), 'input length and A/C/G/T alphabet')
require(sha256(sequence.encode()).hexdigest() == EXPECTED_SEQ_SHA, 'input sequence SHA-256')
ns = {'w': 'http://schemas.openxmlformats.org/wordprocessingml/2006/main'}
with ZipFile(doc) as z:
    root = ET.fromstring(z.read('word/document.xml'))
paragraphs = [''.join(t.text or '' for t in p.findall('.//w:t', ns))
              for p in root.findall('.//w:body/w:p', ns)]
candidates = [s.upper() for s in paragraphs if s and set(s.upper()) <= set('ACGT')]
require(candidates == [sequence], 'DOCX sequence exactly matches FASTA')

with (ROOT / 'results' / 'PAvirus_cds_final_merged_output.tsv').open(newline='') as fh:
    rows = list(csv.DictReader(fh, delimiter='\t'))
require(len(rows) == 99 and len({r['gene'] for r in rows}) == 99, '99 distinct PHAROKKA CDS rows')
require(Counter(r['category'] for r in rows)['unknown function'] == 73, '73 CDSs in unknown-function category')
toxin = [r for r in rows if r['gene'] == 'PAVTMP_CDS_0063']
require(len(toxin) == 1 and toxin[0]['annot'] == 'toxin' and toxin[0]['phrog'] == '6271'
        and {int(toxin[0]['start']), int(toxin[0]['stop'])} == {40460,40750},
        'PHROG toxin-labeled candidate and coordinates match raw results')

raw = {r['gene']: (min(int(r['start']), int(r['stop'])), max(int(r['start']), int(r['stop'])), r['strand'])
       for r in rows}
gff = {}
for line in (ROOT / 'results' / 'PAvirus.gff').read_text().splitlines():
    if line.startswith('##FASTA'):
        break
    if not line or line.startswith('#'):
        continue
    fields = line.split('\t')
    require(len(fields) == 9, 'GFF feature has nine fields')
    if fields[2] == 'CDS':
        attrs = dict(kv.split('=', 1) for kv in fields[8].split(';') if '=' in kv)
        gff[unquote(attrs['ID'])] = (int(fields[3]), int(fields[4]), fields[6])
require(gff == raw, 'GFF and merged TSV CDS identifiers, coordinates, and strands match')

with (ROOT / 'analysis' / 'PAvirus_gene_annotations.csv').open(newline='') as fh:
    summarized = list(csv.DictReader(fh))
summary = {r['locus_tag']: (int(r['start_1_based']), int(r['end_1_based']), r['strand']) for r in summarized}
require(summary == raw, 'CSV and raw TSV CDS identifiers, coordinates, and strands match')

tbl_coords = []
for line in (ROOT / 'results' / 'PAvirus.tbl').read_text().splitlines():
    fields = line.split('\t')
    if len(fields) >= 3 and fields[2] == 'CDS':
        a, b = int(fields[0].lstrip('<>')), int(fields[1].lstrip('<>'))
        tbl_coords.append((min(a,b), max(a,b), '+' if a <= b else '-'))
require(Counter(tbl_coords) == Counter(raw.values()), 'feature table CDS coordinates and strands match')
protein_count = sum(1 for line in (ROOT / 'results' / 'phanotate.faa').open() if line.startswith('>'))
require(protein_count == len(raw), 'protein FASTA count matches CDS count')
for filename in ('top_hits_card.tsv', 'top_hits_vfdb.tsv'):
    require(len((ROOT / 'results' / filename).read_text().splitlines()) == 1,
            f'{filename} contains a header and no hits')
require('Pharokka has finished.' in (ROOT / 'provenance' / 'run_console.log').read_text(),
        'successful PHAROKKA run is present in original log')

selected_replay_files = ('PAvirus.gbk', 'PAvirus.gff', 'PAvirus.tbl',
    'PAvirus_cds_final_merged_output.tsv', 'PAvirus_cds_functions.tsv',
    'PAvirus_length_gc_cds_density.tsv', 'PAvirus_top_hits_mash_inphared.tsv',
    'phanotate.faa', 'phanotate.ffn', 'top_hits_card.tsv', 'top_hits_vfdb.tsv')
for filename in selected_replay_files:
    original = ROOT / 'results' / filename
    replay = ROOT / 'replay_results' / filename
    require(original.is_file() and replay.is_file() and original.read_bytes() == replay.read_bytes(),
            f'original and replay files are byte-identical: {filename}')

print('\nIntegrity checks do not prove biological genome completeness or protein function.')
