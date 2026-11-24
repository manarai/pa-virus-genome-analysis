#!/usr/bin/env python3
"""Recreate the gene table and QC summary from PHAROKKA output; no curation."""
import argparse
import csv
import json
from collections import Counter
from hashlib import sha256
from pathlib import Path

from Bio import SeqIO

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument('--input', required=True, type=Path, help='Input FASTA used by PHAROKKA')
parser.add_argument('--results', required=True, type=Path, help='Directory containing PAvirus.gbk and TSV outputs')
parser.add_argument('--extraction-report', required=True, type=Path, help='JSON report produced by extract_genome.py')
parser.add_argument('--output-dir', required=True, type=Path, help='Directory for the derived CSV and JSON')
args = parser.parse_args()
args.output_dir.mkdir(parents=True, exist_ok=True)
input_record = SeqIO.read(args.input, 'fasta')
gbk = SeqIO.read(args.results / 'PAvirus.gbk', 'genbank')
features = {f.qualifiers['locus_tag'][0]: f for f in gbk.features if f.type == 'CDS'}
report = json.loads(args.extraction_report.read_text())
marked = [tuple(interval) for interval in report['green_highlight_intervals']]
with (args.results / 'PAvirus_cds_final_merged_output.tsv').open(newline='') as handle:
    rows = list(csv.DictReader(handle, delimiter='\t'))
if len(rows) != len(features) or len({r['gene'] for r in rows}) != len(rows):
    raise ValueError('Merged CDS table and GenBank CDS count or identifiers disagree')
if str(input_record.seq).upper() != str(gbk.seq).upper():
    raise ValueError('Input FASTA and output GenBank nucleotide sequences disagree')
sequence_hash = sha256(str(input_record.seq).upper().encode()).hexdigest()
if sequence_hash != report['sequence_sha256']:
    raise ValueError('Input FASTA does not match the extraction report')
columns = ['locus_tag', 'start_1_based', 'end_1_based', 'strand', 'length_nt',
           'predicted_product', 'functional_category', 'phrog_id',
           'mmseqs_sequence_identity', 'mmseqs_evalue', 'pyhmmer_evalue',
           'overlapping_document_highlight_intervals', 'quality_review_note']
qc = {'fasta_id': input_record.id, 'length_nt': len(input_record),
      'input_and_gbk_sequences_match': True, 'sequence_sha256': sequence_hash,
      'gbk_topology_value_not_independently_validated': gbk.annotations.get('topology'),
      'genbank_cds_count': len(features),
      'functional_categories': dict(Counter(row['category'] for row in rows)),
      'missing_terminal_stop_cds': [], 'alternative_start_translation_mismatch_cds': [],
      'other_translation_mismatch_cds': [], 'translation_exceptions': []}
with (args.output_dir / 'PAvirus_gene_annotations.csv').open('w', newline='') as handle:
    writer = csv.DictWriter(handle, fieldnames=columns)
    writer.writeheader()
    for row in rows:
        feature = features[row['gene']]
        start, end = int(feature.location.start) + 1, int(feature.location.end)
        seq = feature.extract(gbk.seq)
        start_codon, end_codon = str(seq[:3]), str(seq[-3:])
        overlap = [f'{a}-{b}' for a, b in marked if a <= end and b >= start]
        notes = []
        table = int(feature.qualifiers.get('transl_table', ['11'])[0])
        if table != 11:
            raise ValueError(f'Unexpected translation table {table} for {row["gene"]}')
        if end_codon not in {'TAA', 'TAG', 'TGA'}:
            qc['missing_terminal_stop_cds'].append(row['gene'])
            notes.append('No terminal stop in this predicted CDS; inspect boundary/partial status')
        try:
            strict = str(seq.translate(table=table, cds=True))
            supplied = feature.qualifiers.get('translation', [''])[0].replace(' ', '').replace('\n', '')
            if strict != supplied:
                if start_codon in {'GTG', 'TTG'} and strict[0] == 'M' and strict[1:] == supplied[1:]:
                    qc['alternative_start_translation_mismatch_cds'].append(row['gene'])
                    notes.append(f'{start_codon} start: output translation starts {supplied[0]}, not initiator M; verify start and translation')
                else:
                    qc['other_translation_mismatch_cds'].append(row['gene'])
                    notes.append('Translation differs from strict CDS translation')
        except Exception as err:
            qc['translation_exceptions'].append({'locus_tag': row['gene'], 'reason': str(err)})
        writer.writerow({'locus_tag': row['gene'], 'start_1_based': start, 'end_1_based': end,
                         'strand': row['strand'], 'length_nt': end-start+1,
                         'predicted_product': row['annot'], 'functional_category': row['category'],
                         'phrog_id': row['phrog'], 'mmseqs_sequence_identity': row['mmseqs_seqIdentity'],
                         'mmseqs_evalue': row['mmseqs_eVal'], 'pyhmmer_evalue': row['pyhmmer_evalue'],
                         'overlapping_document_highlight_intervals': '; '.join(overlap),
                         'quality_review_note': '; '.join(notes)})
qc['feature_table_cds_count'] = sum(1 for line in (args.results / 'PAvirus.tbl').read_text().splitlines()
                                   if len(line.split('\t')) >= 3 and line.split('\t')[2] == 'CDS')
qc['protein_fasta_count'] = len(list(SeqIO.parse(args.results / 'phanotate.faa', 'fasta')))
if qc['feature_table_cds_count'] != len(features) or qc['protein_fasta_count'] != len(features):
    raise ValueError('CDS count differs among GenBank, feature table, and protein FASTA')
(args.output_dir / 'automated_output_checks.json').write_text(json.dumps(qc, indent=2) + '\n')
print(json.dumps(qc, indent=2))
