#!/usr/bin/env python3
"""Summarize an unmodified PHAROKKA run; does not curate or correct its output."""
from Bio import SeqIO
from collections import Counter
from hashlib import sha256
from pathlib import Path
import csv
import json

root = Path(__file__).resolve().parent
res = root / 'results'
fasta = SeqIO.read(root / 'input_PA_virus_provisional.fasta', 'fasta')
gbk = SeqIO.read(res / 'PAvirus.gbk', 'genbank')
features = {f.qualifiers['locus_tag'][0]: f for f in gbk.features if f.type == 'CDS'}
marked = [(43796, 43880), (44475, 44576), (45830, 45946), (71958, 71984)]
with (res / 'PAvirus_cds_final_merged_output.tsv').open(newline='') as handle:
    rows = list(csv.DictReader(handle, delimiter='\t'))
assert len(rows) == len(features) == 99
assert str(fasta.seq).upper() == str(gbk.seq).upper()
columns = ['locus_tag', 'start_1_based', 'end_1_based', 'strand', 'length_nt',
           'predicted_product', 'functional_category', 'phrog_id',
           'mmseqs_sequence_identity', 'mmseqs_evalue', 'pyhmmer_evalue',
           'overlapping_document_highlight_intervals', 'quality_review_note']
qc = {'fasta_id': fasta.id, 'length_nt': len(fasta),
      'input_and_gbk_sequences_match': True,
      'sequence_sha256': sha256(str(fasta.seq).upper().encode()).hexdigest(),
      'gbk_topology_value_not_independently_validated': gbk.annotations.get('topology'),
      'genbank_cds_count': len(features), 'functional_categories': dict(Counter(r['category'] for r in rows)),
      'missing_terminal_stop_cds': [], 'alternative_start_translation_mismatch_cds': [],
      'other_translation_mismatch_cds': [], 'translation_exceptions': []}
with (root / 'PAvirus_gene_annotations.csv').open('w', newline='') as handle:
    writer = csv.DictWriter(handle, fieldnames=columns)
    writer.writeheader()
    for row in rows:
        feature = features[row['gene']]
        start, end = int(feature.location.start) + 1, int(feature.location.end)
        seq = feature.extract(gbk.seq)
        start_codon, end_codon = str(seq[:3]), str(seq[-3:])
        overlap = [f'{a}-{b}' for a, b in marked if a <= end and b >= start]
        notes = []
        if end_codon not in {'TAA', 'TAG', 'TGA'}:
            qc['missing_terminal_stop_cds'].append(row['gene'])
            notes.append('No terminal stop in this predicted CDS; inspect boundary/partial status')
        try:
            strict = str(seq.translate(table=11, cds=True))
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
qc['feature_table_cds_count'] = sum(1 for line in (res / 'PAvirus.tbl').read_text().splitlines()
                                   if len(line.split('\t')) >= 3 and line.split('\t')[2] == 'CDS')
qc['protein_fasta_count'] = len(list(SeqIO.parse(res / 'phanotate.faa', 'fasta')))
(root / 'automated_output_checks.json').write_text(json.dumps(qc, indent=2) + '\n')
print(json.dumps(qc, indent=2))
