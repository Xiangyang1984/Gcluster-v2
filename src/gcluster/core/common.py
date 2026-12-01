import csv, gzip, json, os, shlex, shutil, subprocess, sys, hashlib
from pathlib import Path
from collections import defaultdict
ROOT=Path(__file__).resolve().parents[3]

def dump(path,obj):
    path=Path(path); path.parent.mkdir(parents=True,exist_ok=True)
    tmp=path.with_name(path.name+'.tmp'); tmp.write_text(json.dumps(obj,ensure_ascii=False,indent=2,allow_nan=False),encoding='utf-8'); tmp.replace(path)

def tsv(path, header, rows):
    path=Path(path); path.parent.mkdir(parents=True,exist_ok=True)
    with path.open('w',encoding='utf-8',newline='') as f:
        w=csv.writer(f,delimiter='\t',lineterminator='\n'); w.writerow(header); w.writerows(rows)

def read_tsv(path):
    with open(path,encoding='utf-8',newline='') as f: yield from csv.DictReader(f,delimiter='\t')

def fa_write(path, records):
    with open(path,'w',encoding='utf-8') as f:
        for name,seq in records:
            f.write('>'+str(name).replace('\n',' ')+'\n')
            for i in range(0,len(seq),80): f.write(str(seq[i:i+80])+'\n')

def open_text(p, encoding='utf-8'):
    with open(p,'rb') as f: gz=f.read(2)==b'\x1f\x8b'
    return gzip.open(p,'rt',encoding=encoding) if gz else open(p,encoding=encoding)

def sha(p):
    h=hashlib.sha256()
    with open(p,'rb') as f:
        for b in iter(lambda:f.read(1048576),b''): h.update(b)
    return h.hexdigest()

def config(path):
    ans={}
    for s in Path(path).read_text().splitlines():
        s=s.strip()
        if s and not s.startswith('#'):
            k,v=s.split('=',1); ans[k.strip().upper()]=v.strip().strip('"').strip("'")
    ans['PUBAUTOTREE_HOME']=ans.get('PUBAUTOTREE_HOME','').replace('${GCLUSTER_HOME}',str(ROOT))
    for k in ans:
        ans[k]=ans[k].replace('${GCLUSTER_HOME}',str(ROOT)).replace('${PUBAUTOTREE_HOME}',ans.get('PUBAUTOTREE_HOME',''))
    return ans

class Runner:
    def __init__(self,out,cfg): self.out=Path(out); self.cfg=cfg; self.out.mkdir(parents=True,exist_ok=True); self.used=set()
    def argv(self,key):
        key=key.upper(); s=self.cfg.get(key,''); s=s.replace('${GCLUSTER_HOME}',str(ROOT)).replace('${PUBAUTOTREE_HOME}',self.cfg.get('PUBAUTOTREE_HOME',''))
        if not s: raise RuntimeError('Not configured: '+key)
        mode=self.cfg.get(key+'_MODE','direct')
        if mode=='conda':
            env=self.cfg.get(key+'_ENV',''); prefix=self.cfg.get(key+'_PREFIX',''); conda=shutil.which(self.cfg.get('CONDA','conda'))
            if not conda or bool(env)==bool(prefix): raise RuntimeError('Configure CONDA and exactly one ENV/PREFIX for '+key)
            return [conda,'run','--no-capture-output','-n' if env else '-p',env or prefix,s]
        if mode!='direct': raise ValueError('Invalid mode for '+key)
        found=shutil.which(s)
        if not found: raise RuntimeError('Missing executable: '+key+' ('+s+')')
        return [found]
    def probe(self,key):
        cmd=self.argv(key)
        if len(cmd)>1: # conda run: verify executable inside selected environment
            result=subprocess.run(cmd[:-1]+['sh','-c','command -v "$1" >/dev/null','sh',cmd[-1]],stdout=subprocess.PIPE,stderr=subprocess.PIPE,timeout=45)
            if result.returncode: raise RuntimeError('Executable/environment unavailable: '+key)
        return cmd
    def exe(self,key):
        self.argv(key); self.used.add(key.upper()); return '@GCLUSTER:'+key.upper()
    def run(self,args,label,cwd=None,stdout=None,env=None):
        args=list(map(str,args)); log=self.out/(label+'.log')
        if args[0].startswith('@GCLUSTER:'): args=self.argv(args[0].split(':',1)[1])+args[1:]
        with log.open('a',encoding='utf-8') as f:
            f.write('$ '+shlex.join(args)+'\n'); f.flush()
            with (open(stdout,'w') if stdout else open(os.devnull,'w')) as dest:
                p=subprocess.run(args,cwd=cwd,stdout=dest if stdout else f,stderr=f,env=env)
            if p.returncode: raise RuntimeError(f'{label} failed ({p.returncode}); see {log}')
    def versions(self,keys=()):
        rows=[]
        for key in sorted(self.used|set(keys)):
            try:
                cmd=self.argv(key); r=subprocess.run(cmd+['--version'],stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True,timeout=8)
                rows.append((key,shlex.join(cmd),(r.stdout or '').splitlines()[0][:300] if r.returncode==0 and r.stdout else 'not reported'))
            except Exception: rows.append((key,'','unavailable or version not reported'))
        tsv(self.out/'software_versions.tsv',['tool','path','version'],rows)
