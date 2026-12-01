#!/usr/bin/env python3
"""Gcluster multi-environment Conda installer with a single path registry."""
import argparse, csv, json, os, re, shlex, shutil, subprocess, sys
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
STANDARD={'core','orthofinder','roary','panaroo','panta','proteinortho','prokka','phylogeny','r','nextflow','amrg_tool'}
ISOLATED={'sonicparanoid':'gcluster2-sonicparanoid','panacota':'gcluster2-panacota','gtdbtk':'gcluster2-gtdbtk'}
MAIN={'core','orthofinder','roary','panaroo','panta','proteinortho','prokka','phylogeny','r','amrfinder','nextflow','amrg_tool'}
CHANNELS=['--override-channels','-c','conda-forge','-c','bioconda','--strict-channel-priority']
def main(argv=None):
 p=argparse.ArgumentParser(description=__doc__)
 g=p.add_mutually_exclusive_group(); g.add_argument('--core',action='store_true'); g.add_argument('--all',action='store_true'); g.add_argument('--profiles',nargs='+')
 p.add_argument('--name','-n',default='gcluster2'); p.add_argument('--conda'); p.add_argument('--python',default='auto',choices=['auto','3.10','3.11','3.12'])
 p.add_argument('--dry-run',action='store_true'); p.add_argument('--solve-only',action='store_true')
 a=p.parse_args(argv)
 if a.dry_run and a.solve_only: p.error('Choose --dry-run or --solve-only')
 with (ROOT/'config/conda_profiles.tsv').open() as f: rows=list(csv.DictReader(f,delimiter='\t'))
 known={r['profile'] for r in rows}
 selected=known if a.all else ({'core','amrg_tool'} if a.core else (set(a.profiles) | ({'core','amrg_tool'} if set(a.profiles or []) & MAIN else set()) if a.profiles else set(STANDARD)))
 if selected-known: p.error('Unknown profiles: '+', '.join(sorted(selected-known)))
 if not re.fullmatch(r'[A-Za-z0-9_.-]+',a.name) or a.name in ('base','root'): p.error('Invalid main environment name')
 conda=shutil.which(a.conda or os.environ.get('CONDA_EXE') or 'conda')
 if not conda: p.error('Conda executable not found; use --conda')
 conda=str(Path(conda).resolve())
 by={r['profile']:r for r in rows}
 groups={a.name: selected & MAIN}
 for profile,env in ISOLATED.items():
  if profile in selected: groups[env]={profile}
 groups={env:ps for env,ps in groups.items() if ps}
 cfg=ROOT/'program_paths.conf'; original=cfg.read_text(); updates={'CONDA':conda}; missing=[]
 def env_prefix(name):
  info=json.loads(subprocess.check_output([conda,'info','--json'],text=True))
  matches=[Path(x).resolve() for x in info.get('envs',[]) if Path(x).name==name]
  if len(matches)>1: raise RuntimeError(f'Multiple Conda environments named {name}; resolve manually')
  return matches[0] if matches else Path(info['envs_dirs'][0])/name
 try:
  for env,profiles in groups.items():
   rr=[by[x] for x in sorted(profiles)]
   pkgs=list(dict.fromkeys(x for r in rr for x in r['packages'].split()))
   if env==a.name: pkgs=[x for x in pkgs if not re.match(r'^python(?:[=<>!~]|$)',x)]; pkgs.insert(0,'python>=3.10,<3.13' if a.python=='auto' else 'python='+a.python)
   prefix=env_prefix(env); exists=(prefix/'conda-meta/history').is_file()
   cmd=[conda,'install' if exists else 'create','--yes','--prefix',str(prefix),*CHANNELS,*pkgs]
   print(f'Environment: {env} ({"update" if exists else "create"})',flush=True)
   print('Profiles: '+', '.join(sorted(profiles)),flush=True)
   print(shlex.join(cmd+(['--dry-run'] if a.solve_only else [])),flush=True)
   if a.dry_run: continue
   if a.solve_only:
    rc=subprocess.run(cmd+['--dry-run']).returncode
    if rc: return rc
    continue
   # First solve without mutation. Refuse any transaction that removes packages.
   plan=subprocess.run(cmd+['--dry-run'],text=True,stdout=subprocess.PIPE,stderr=subprocess.STDOUT)
   if plan.returncode: raise RuntimeError(f'Dependency solve failed for {env}:\n{plan.stdout[-5000:]}')
   if re.search(r'The following packages will be REMOVED:',plan.stdout):
    raise RuntimeError(f'Refusing {env} update because Conda proposes package removals. Review dry-run and install this profile in a fresh compatible environment.')
   protected={'python','perl','numpy','scipy','biopython','prodigal','diamond','mmseqs2','blast','mcl','hmmer','orthofinder','roary','panaroo','panta','proteinortho','prokka','mafft','iqtree','raxml-ng','fasttree','skani','r-base','r-ape','r-phangorn','r-mass','r-matrix','r-reshape2','r-openmx','r-stringr','nextflow','ncbi-amrfinderplus','perl-bioperl','openjdk','muscle','snp-sites','cairosvg','matplotlib','pandas','rapidfuzz'}
   updated=re.search(r'The following packages will be UPDATED:(.*?)(?:\n\s*The following|\n\s*\n|$)',plan.stdout,re.S)
   downgraded=re.search(r'The following packages will be DOWNGRADED:(.*?)(?:\n\s*The following|\n\s*\n|$)',plan.stdout,re.S)
   changed=set()
   for block in (updated,downgraded):
    if block:
     changed.update(re.findall(r'^\s*([A-Za-z0-9_.-]+)\s+',block.group(1),re.M))
   dangerous=changed & protected
   if dangerous or downgraded:
    raise RuntimeError(f'Refusing {env} update because Conda proposes changes to protected core packages: {sorted(dangerous) or "non-core downgrades"}. Review the solve plan and use a separate environment.')
   print(plan.stdout[-2500:])
   if subprocess.run(cmd).returncode: raise RuntimeError(f'Conda transaction failed for {env}')
   for r in rr:
    for spec in r['tools'].split():
     key,candidates=spec.split(':',1); names=candidates.split('|')
     exe=next((prefix/'bin'/n for n in names if (prefix/'bin'/n).is_file() and os.access(prefix/'bin'/n,os.X_OK)),None)
     if exe is None: missing.append(f'{key} ({env})'); continue
     updates.update({key:str(exe),key+'_MODE':'conda',key+'_ENV':'',key+'_PREFIX':str(prefix)})
   if env==a.name:
    py=env_prefix(env)/'bin/python'
    subprocess.run([conda,'run','--no-capture-output','-p',str(env_prefix(env)),str(py),'-c','import Bio,numpy,scipy,cairosvg,rapidfuzz'],check=True)
   if env in ISOLATED.values():
    for r in rr:
     for spec in r['tools'].split():
      key=spec.split(':',1)[0]
      updates[key+'_ENV']=env; updates[key+'_PREFIX']=''
   if missing: raise RuntimeError('Selected executable(s) not found: '+', '.join(missing))
   if a.dry_run or a.solve_only: continue
  # Write all environment path updates once, after every selected environment succeeds.
  if a.dry_run or a.solve_only: return 0
  shutil.copyfile(cfg,cfg.with_suffix('.conf.before_install'))
  lines=[]
  for line in original.splitlines():
   key=line.split('=',1)[0].strip() if '=' in line and not line.lstrip().startswith('#') else None
   lines.append(key+'='+updates.pop(key) if key in updates else line)
  lines.extend(k+'='+v for k,v in updates.items())
  tmp=cfg.with_suffix('.tmp'); tmp.write_text('\n'.join(lines)+'\n'); tmp.replace(cfg)
  print('Configured:',cfg)
  print('Completed environments:',', '.join(groups))
  return 0
 except (OSError,ValueError,subprocess.CalledProcessError,RuntimeError) as e:
  print('Installation error:',e,file=sys.stderr); return 1
 return 0
if __name__=='__main__': raise SystemExit(main())
