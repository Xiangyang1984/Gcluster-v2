"""Read bacterial GFF3 with an embedded FASTA; no external database or GFF library."""
from collections import defaultdict
from urllib.parse import unquote
from Bio import SeqIO
from Bio.SeqFeature import SeqFeature, SimpleLocation, CompoundLocation
from io import StringIO

def records(handle):
    features=defaultdict(list); grouped={}; fasta=[]; in_fasta=False
    for line in handle:
        if line.startswith('##FASTA'):
            in_fasta=True; continue
        if in_fasta:
            fasta.append(line);continue
        if not line.strip() or line.startswith('#'):continue
        parts=line.rstrip('\r\n').split('\t')
        if len(parts)!=9:raise ValueError('GFF3 row must have nine columns')
        c,_,kind,s,e,_,st,phase,attr=parts
        if kind not in ('CDS','tRNA','rRNA','ncRNA','tmRNA','misc_RNA'):continue
        if st not in ('+','-') or (kind=='CDS' and phase not in ('0','1','2')):raise ValueError('CDS requires valid GFF strand and phase')
        attrs={}
        for token in attr.split(';'):
            if not token:continue
            if '=' not in token:raise ValueError('GFF3 attributes must use key=value')
            k,v=token.split('=',1);attrs[unquote(k)]=unquote(v)
        s,e=int(s)-1,int(e)
        if s<0 or e<=s:raise ValueError('Invalid GFF coordinates')
        c=unquote(c);strand=1 if st=='+' else -1
        loc=SimpleLocation(s,e,strand=strand); key=(c,kind,attrs.get('ID') or attrs.get('Parent') or str(len(features[c])))
        if key not in grouped:
            grouped[key]=[];features[c].append(key)
        grouped[key].append((loc,int(phase) if kind=='CDS' else 0,attrs))
    if not fasta:raise ValueError('GFF3 requires embedded FASTA (##FASTA)')
    seen=set()
    for rec in SeqIO.parse(StringIO(''.join(fasta)),'fasta'):
        if rec.id in seen:raise ValueError('Duplicate GFF contig: '+rec.id)
        seen.add(rec.id)
        for key in features.get(rec.id,[]):
            items=grouped[key]; strands={x[0].strand for x in items}
            if len(strands)!=1:raise ValueError('Mixed-strand compound CDS')
            strand=items[0][0].strand;items.sort(key=lambda x:int(x[0].start),reverse=strand==-1)
            loc=items[0][0] if len(items)==1 else CompoundLocation([x[0] for x in items]); attrs=items[0][2]; q={'locus_tag':[attrs.get('locus_tag',attrs.get('ID',''))],'product':[attrs.get('product','')],'codon_start':[str(items[0][1]+1)],'gene':[attrs.get('gene','')]}
            if attrs.get('pseudo','').lower() in ('true','yes','1') or attrs.get('pseudogene'):q['pseudo']=['']
            if 'transl_table' in attrs:q['transl_table']=[attrs['transl_table']]
            rec.features.append(SeqFeature(loc,type=key[1],qualifiers=q))
        yield rec
    if set(features)-seen:raise ValueError('GFF references contigs absent from embedded FASTA')
