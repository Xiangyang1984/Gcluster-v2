"""Shared single-copy core selection and concatenation for both tree engines."""
import math
import re
import subprocess
from collections import defaultdict
from pathlib import Path
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.Data import CodonTable
from gcluster.core.common import fa_write, tsv


def select_core(db,mapping,gids,occupancy,alphabet):
    """Reject a family with multiple copies even if one is partial. Exclude
    partial/missing sequences from occupancy. Count against ALL valid genomes."""
    groups=defaultdict(list); valid=set(gids)
    for gene,family in mapping.items():
        if not family.startswith('UNASSIGNED_'): groups[family].append(gene)
    minimum=max(2,math.ceil(len(gids)*occupancy/100-1e-12))
    for family,genes in sorted(groups.items()):
        if len(genes)<minimum: continue
        by_genome=defaultdict(list)
        for gene in genes:
            row=db.get('gene',gene)
            if row is None or row['genome'] not in valid: raise ValueError('Invalid core family member '+gene)
            by_genome[row['genome']].append(row)
        if any(len(v)>1 for v in by_genome.values()): continue
        field='nt' if alphabet=='nucleotide' else 'aa'
        usable={g:(v[0]['id'],v[0][field]) for g,v in by_genome.items() if not v[0]['partial'] and v[0][field]}
        if len(usable)>=minimum: yield family,usable


def muscle_mode(runner):
    cmd=runner.argv('MUSCLE')
    for flag in ('-version','-h','-help'):
        p=subprocess.run(cmd+[flag],capture_output=True,text=True,timeout=30); text=p.stdout+p.stderr
        m=re.search(r'MUSCLE\s+v?(\d+)(?:\.\d+)?',text,re.I)
        if m and int(m[1])==3: return 3
        if m and int(m[1])>=5: return 5
        if '-align' in text and '-output' in text: return 5
        if '-in' in text and '-out' in text: return 3
    raise ValueError('Unsupported MUSCLE CLI; configure MUSCLE v3 or v5')


def codon_pair(nt,aa,table=11):
    """Return CDS (terminal stop removed) only if it translates to the prepared protein."""
    nt=nt.upper(); aa=aa.upper().rstrip('*')
    if not nt or not aa or len(nt)%3: return None
    try: translated=str(Seq(nt).translate(table=table))
    except (ValueError,CodonTable.TranslationError): return None
    if translated.endswith('*'): translated=translated[:-1]; nt=nt[:-3]
    if len(translated)!=len(aa) or '*' in translated: return None
    if translated and aa[0]=='M' and nt[:3] in CodonTable.unambiguous_dna_by_id[table].start_codons:
        translated='M'+translated[1:]
    if translated!=aa: return None
    return nt,aa

def backtranslate(protein_alignment,cds):
    i=0; out=[]
    for c in protein_alignment:
        if c=='-': out.append('---')
        else: out.append(cds[i:i+3]); i+=3
    if i!=len(cds): raise ValueError('Protein alignment and CDS lengths disagree')
    return ''.join(out)

def build_alignment(db,mapping,gids,out,runner,a,alphabet='protein',aligner='mafft'):
    out.mkdir(parents=True,exist_ok=True); temp=out/'alignment_work'; temp.mkdir()
    aln={g:[] for g in gids}; selected=[]; mode=None
    members=out/'core_members.tsv'; excluded=[]
    codon=aligner=='codon'
    minimum=max(2,math.ceil(len(gids)*a.core_percent/100-1e-12))
    with members.open('w') as f:
        f.write('family\tgenome\tgene\n')
        for family,usable in select_core(db,mapping,gids,a.core_percent,alphabet):
            cds={}; input_seqs={g:v[1] for g,v in usable.items()}
            if codon:
                for g,(gene,nt) in list(usable.items()):
                    pair=codon_pair(nt,db.get('gene',gene)['aa'],getattr(a,'genetic_code',11))
                    if pair is None:
                        excluded.append((family,g,gene,'CDS/protein translation mismatch or invalid coding frame')); del usable[g]; del input_seqs[g]
                    else: cds[g],input_seqs[g]=pair
                if len(usable)<minimum: continue
            inp=temp/'current.fa'; tmp=temp/'current.aln'; fa_write(inp,sorted(input_seqs.items()))
            if tmp.exists(): tmp.unlink()
            if aligner=='muscle':
                if mode is None: mode=muscle_mode(runner)
                args=['-align',inp,'-output',tmp,'-threads',a.threads] if mode==5 else ['-in',inp,'-out',tmp]
                runner.run([runner.exe('muscle'),*args],'core_muscle')
            else: runner.run([runner.exe('mafft'),'--auto','--amino' if codon or alphabet=='protein' else '--nuc','--thread',a.threads,inp],'core_mafft',stdout=tmp)
            records={}; lengths=set()
            for r in SeqIO.parse(tmp,'fasta'):
                if r.id in records: raise ValueError('Duplicate core alignment sequence')
                records[r.id]=str(r.seq); lengths.add(len(r.seq))
            if set(records)!=set(usable) or len(lengths)!=1 or not next(iter(lengths)): raise ValueError('Invalid core alignment: '+family)
            length=lengths.pop()
            for g,s in records.items():
                if s.replace('-','').upper()!=input_seqs[g].upper(): raise ValueError('Alignment changed input sequence: '+family+' '+g)
            if codon:
                records={g:backtranslate(s,cds[g]) for g,s in records.items()}; length*=3
            selected.append((family,len(usable),length))
            for g in gids: aln[g].append(records.get(g,'-'*length))
            for g,(gene,_) in sorted(usable.items()): f.write(f'{family}\t{g}\t{gene}\n')
    tsv(out/'core_families.tsv',['family','genomes','alignment_length'],selected)
    frac=format(a.core_percent/100,'.15g'); (out/f'coreGeneId_{frac}.txt').write_text(''.join(f+'\n' for f,_,_ in selected))
    tsv(out/'summary_statistics.txt',['Metric','Value'],[('Selected_single_copy_core_groups',len(selected)),('Core_occupancy_fraction',frac),('Minimum_present_genomes',max(2,math.ceil(len(gids)*a.core_percent/100-1e-12))),('Alignment_alphabet',alphabet)])
    tsv(out/'core_codon_excluded.tsv',['family','genome','gene','reason'],excluded)
    from gcluster.phylogeny.tree import TreeUnavailable
    if not selected:
        import shutil
        shutil.rmtree(temp)
        (out/'core_gene_alignment.aln').touch()
        raise TreeUnavailable('No single-copy core families at requested occupancy; lower --core-percent or use another tree method')
    if any(not any(set(s.upper())-({'-','N','?'} if alphabet=='nucleotide' else {'-','X','?'}) for s in aln[g]) for g in gids): raise TreeUnavailable('At least one genome has no informative core alignment; adjust occupancy or use another tree method')
    dest=out/'core_gene_alignment.aln'; fa_write(dest,((g,''.join(s)) for g,s in aln.items()))
    import shutil
    shutil.rmtree(temp)
    return dest
