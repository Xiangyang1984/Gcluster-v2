"""Plain UTF-8 JSONL tables. In-memory offset indexes, no database dependency.
Rows are append-only; a later row with the same key replaces an older row.
Sequences stay on disk. Public interchange files are TSV/FASTA.
"""
import json
from pathlib import Path
from collections import defaultdict
from operator import itemgetter

SCHEMAS={
 'genome':('id name source sha256 status note','id','status'),
 'contig':('id genome name seq circular','id','genome'),
 'gene':('id genome contig start end strand locus product nt aa partial feature_type gene_name','id','genome contig'),
 'hit':('gene target ref identity qcov scov evalue bits status','gene target','status target'),
 'region':('id genome anchor target contig left_missing right_missing seq signature gct','id','target genome'),
 'feature':('region gene position start end strand family','region gene','region gene'),
 'family':('gene family','gene','family'),
 'functional':('gene kind reference labels identity query_coverage reference_coverage evalue bitscore','gene kind reference','gene kind'),
 'color':('family color','family',''),
}
class Row(tuple):
    def __new__(cls,fields,values):
        obj=super().__new__(cls,values); obj.fields=tuple(fields); return obj
    def __getitem__(self,k): return super().__getitem__(self.fields.index(k) if isinstance(k,str) else k)
    def keys(self): return self.fields
class Table:
    def __init__(self,path,fields,pk,secondary):
        self.path=path; self.fields=fields.split(); self.pk=pk.split(); self.secondary=secondary.split(); self.offsets={}; self.index={k:defaultdict(set) for k in self.secondary}
        self.fp=path.open('a+b'); self.fp.seek(0)
        while True:
            pos=self.fp.tell(); line=self.fp.readline()
            if not line: break
            self._index(self.decode(line),pos)
    def decode(self,line):
        values=json.loads(line)
        if self.path.stem=='gene' and len(values)==11: values += ['CDS','']
        if len(values)!=len(self.fields): raise ValueError('Invalid row in '+str(self.path))
        return Row(self.fields,values)
    def key(self,row): return tuple(row[k] for k in self.pk)
    def _index(self,row,pos):
        key=self.key(row)
        # indexed fields never change except genome.status; filter stale index entries on lookup.
        self.offsets[key]=pos
        for k,idx in self.index.items(): idx[row[k]].add(key)
    def add(self,values):
        if len(values)!=len(self.fields): raise ValueError('Wrong field count for '+str(self.path))
        row=Row(self.fields,values); self.fp.seek(0,2); pos=self.fp.tell(); self.fp.write((json.dumps(list(row),ensure_ascii=False,separators=(',',':'))+'\n').encode()); self._index(row,pos)
    def get(self,key):
        if not isinstance(key,tuple): key=(key,)
        if key not in self.offsets: return None
        self.fp.seek(self.offsets[key]); return self.decode(self.fp.readline())
    def rows(self,**where):
        candidates=[self.index[k].get(v,set()) for k,v in where.items() if k in self.index]
        keys=sorted(min(candidates,key=len)) if candidates else self.offsets
        for key in keys:
            row=self.get(key)
            if all(row[k]==v for k,v in where.items()): yield row
    def update(self,key,**changes):
        row=dict(self.get(key)); row.update(changes); self.add(tuple(row[k] for k in self.fields))
    def close(self): self.fp.close()
class Store:
    def __init__(self,path):
        path=Path(path); path.mkdir(parents=True,exist_ok=True); schema_file=path/'schema.json';
        schema_file.write_text(json.dumps({k:{'columns':v[0].split(),'primary_key':v[1].split(),'updates':'last record wins'} for k,v in SCHEMAS.items()},indent=2))
        self.tables={n:Table(path/(n+'.jsonl'),*schema) for n,schema in SCHEMAS.items()}
    def add(self,t,row): self.tables[t].add(row)
    def extend(self,t,rows):
        for r in rows: self.add(t,r)
    def get(self,t,key): return self.tables[t].get(key)
    def rows(self,t,**where): return self.tables[t].rows(**where)
    def update(self,t,key,**changes): self.tables[t].update(key,**changes)
    def select(self,t,fields=None,where=None,order=None,distinct=False,**eq):
        rows=self.rows(t,**eq)
        if where: rows=filter(where,rows)
        if order: rows=iter(sorted(rows,key=lambda r:tuple(r[k] for k in order.split())))
        if fields: rows=(Row(fields.split(),[r[k] for k in fields.split()]) for r in rows)
        if distinct:
            seen=set(); rows=(r for r in rows if not (r in seen or seen.add(r)))
        return rows
    def commit(self):
        for t in self.tables.values(): t.fp.flush()
    def close(self):
        for t in self.tables.values(): t.close()
    def __enter__(self): return self
    def __exit__(self,*args): self.close()
    def positive_hits(self):
        return self.rows('hit',status='positive')
    def positive_genes(self,field):
        for g in sorted({h['gene'] for h in self.positive_hits()}): yield g,self.get('gene',g)[field]
    def region_features(self,rid): return self.select('feature',order='position',region=rid)
    def valid_genomes(self): return sorted(g['id'] for g in self.rows('genome',status='valid'))
