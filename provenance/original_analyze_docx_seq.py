from zipfile import ZipFile
from lxml import etree
from pathlib import Path
from collections import Counter
import re, hashlib, json
src=Path('/home/ubuntu/upload/2PAvirusgapflledbyeurofinseq.docx')
ns={'w':'http://schemas.openxmlformats.org/wordprocessingml/2006/main'}
with ZipFile(src) as z:
    root=etree.fromstring(z.read('word/document.xml'))
    core=etree.fromstring(z.read('docProps/core.xml'))
    app=etree.fromstring(z.read('docProps/app.xml'))
paras=[]
for pel in root.xpath('.//w:body/w:p',namespaces=ns):
    txt=''.join(pel.xpath('.//w:t/text()',namespaces=ns))
    # formatting summary by run text and color/highlight
    runs=[]
    for r in pel.xpath('./w:r',namespaces=ns):
        rt=''.join(r.xpath('.//w:t/text()',namespaces=ns))
        if rt:
            color=r.xpath('./w:rPr/w:color/@w:val',namespaces=ns)
            hi=r.xpath('./w:rPr/w:highlight/@w:val',namespaces=ns)
            runs.append((rt,color[0] if color else None,hi[0] if hi else None))
    paras.append((txt,runs,pel))
print('paragraph_count',len(paras))
print('table_count',len(root.xpath('.//w:tbl',namespaces=ns)))
print('document_body_child_types',[etree.QName(x).localname for x in root.xpath('./w:body/*',namespaces=ns)])
for i,(txt,runs,pel) in enumerate(paras,1):
    if i<=10 or i>len(paras)-5:
        print('P%04d len=%d atgc_frac=%.6f nonatgc=%d tabs=%d br=%d text=%r runs=%s' % (i,len(txt),sum(c in 'ACGTacgt' for c in txt)/len(txt) if txt else 0,sum(c not in 'ACGTacgt' for c in txt),len(pel.xpath('.//w:tab',namespaces=ns)),len(pel.xpath('.//w:br|.//w:cr',namespaces=ns)),txt[:100],[(len(a),b,c) for a,b,c in runs[:8]]))
# candidate sequence paragraphs: text nonempty and all chars ACGT (case insensitive)
seqidx=[i for i,(txt,runs,pel) in enumerate(paras,1) if txt and set(txt.upper()) <= set('ACGT')]
nearidx=[i for i,(txt,runs,pel) in enumerate(paras,1) if txt and sum(c.upper() in 'ACGT' for c in txt)/len(txt)>.95]
print('all_ACGT_paragraphs',len(seqidx),'first_last',seqidx[:5],seqidx[-5:])
print('near_ACGT_paragraphs',len(nearidx),'first_last',nearidx[:5],nearidx[-5:])
# Run-level colors across candidate seq paragraphs
col=Counter(); seq_parts=[]
for i in seqidx:
    txt,runs,pel=paras[i-1]; seq_parts.append(txt.upper())
    for rt,c,h in runs: col[c or '(default)']+=len(rt)
print('candidate_raw_chars',sum(map(len,seq_parts)),'run_colors',col)
# ensure candidate paragraphs form one sequence block, report gaps in paragraph indices and lengths
print('candidate_index_gaps',[(a,b) for a,b in zip(seqidx,seqidx[1:]) if b!=a+1][:20])
print('candidate_lengths_counter',Counter(map(len,seq_parts)).most_common(20))
seq=''.join(seq_parts)
print('sequence_len',len(seq))
print('sequence_sha256',hashlib.sha256(seq.encode()).hexdigest())
print('base_counts',dict(Counter(seq)))
print('non_ACGT',[(i,c) for i,c in enumerate(seq,1) if c not in 'ACGT'][:20])
# inspect first/last and selected run transitions/colors
print('seq_start',seq[:120]); print('seq_end',seq[-120:])
# Create FASTA with explicit provenance note, line wrap 80
fasta=Path('/home/ubuntu/pa_genome_extracted.fasta')
with fasta.open('w') as f:
    f.write('>pa_genome_extracted|source=2PAvirusgapflledbyeurofinseq.docx|doc_claimed_size=71984_bp|extracted_ACGT_only\n')
    for j in range(0,len(seq),80): f.write(seq[j:j+80]+'\n')
print('fasta_written',fasta,'bytes',fasta.stat().st_size)
# metadata
print('core_xml',etree.tostring(core,encoding='unicode'))
print('app_xml',etree.tostring(app,encoding='unicode'))
