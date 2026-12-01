"""Version-aware family file normalization, with strict membership checking downstream."""
import csv, re
from pathlib import Path

def orthofinder_groups(root,mode):
    names=('MCL_Orthogroups.tsv','Orthogroups.tsv') if mode=='mcl' else ('N0.tsv','Orthogroups.tsv')
    for name in names:
        files=list(Path(root).rglob(name))
        if len(files)>1: raise ValueError('Ambiguous OrthoFinder result '+name)
        if not files: continue
        groups={}
        with files[0].open() as f:
            rows=csv.reader(f,delimiter='\t'); header=next(rows,[])
            if not header: raise ValueError('Empty OrthoFinder result')
            start=3 if name=='N0.tsv' else 1
            for r in rows:
                if not r: continue
                if len(r)!=len(header): raise ValueError('Malformed OrthoFinder table')
                groups[r[0]]=[g.strip() for cell in r[start:] for g in cell.split(',') if g.strip()]
        return groups
    raise RuntimeError('No expected OrthoFinder family table; use explicit import for other output versions')

def pangenome_groups(path,ids):
    groups={}
    with open(path,newline='') as f:
        reader=csv.reader(f); head=next(reader,[])
        cols=[i for i,x in enumerate(head) if re.fullmatch(r'G\d+(?:\.gff)?',x)]
        if not cols: raise ValueError('No genome columns in pangenome CSV')
        for r in reader:
            if not r: continue
            if len(r)!=len(head): raise ValueError('Malformed pangenome CSV')
            genes=[]
            for i in cols:
                genes.extend(re.findall(r'G\d+_P\d+',r[i]))
            if genes: groups[r[0]]=genes
    return groups


def proteinortho_groups(path):
    groups={}
    with open(path) as f:
        reader=csv.reader(f,delimiter='\t'); head=next(reader,[])
        if len(head)<4 or not head[0].startswith('#'): raise ValueError('Invalid Proteinortho header')
        for i,row in enumerate(reader,1):
            if not row: continue
            if len(row)!=len(head): raise ValueError('Invalid Proteinortho row')
            groups[str(i)]=[g.strip() for cell in row[3:] for g in cell.split(',') if g.strip() not in ('','*')]
    return groups
