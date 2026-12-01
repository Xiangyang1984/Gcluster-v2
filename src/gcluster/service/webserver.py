"""Small trusted-user web service. Deploy behind an authenticated reverse proxy.
No database, no arbitrary tool paths from requests, serialized analysis jobs.
"""
import os, sys, uuid, re, json, shutil, subprocess, zipfile, mimetypes, html, threading
from pathlib import Path
from http.server import ThreadingHTTPServer, BaseHTTPRequestHandler
from urllib.parse import urlsplit, unquote
from email.parser import BytesParser
from email.policy import default
from concurrent.futures import ThreadPoolExecutor
from gcluster.core.common import ROOT, dump
from gcluster.homology.registry import ENGINES, resolve_scope
from gcluster.cli.arguments import METHODS
from gcluster.homology.shared_families import TREE_TOOLS
WEB_TREE_TOOLS=tuple(k for k in TREE_TOOLS if k=='auto' or ENGINES[k].web)


FORM='''<!doctype html><meta charset="utf-8"><title>Gcluster v3</title><style>body{font:16px system-ui;max-width:850px;margin:40px auto;padding:0 16px}label{display:block;margin:12px 0}input,select,button{padding:7px}fieldset{margin:15px 0}small{color:#555}</style><h1>Gcluster v3</h1><p>Gene-centric genomic context analysis</p><form method="post" action="/submit" enctype="multipart/form-data"><fieldset><legend>Inputs</legend><label>Genome files (ZIP of FASTA or GenBank files) <input name="genomes" type="file" accept=".zip"></label><label>Or public assembly accessions (one versioned accession per line)<br><textarea name="accessions" rows="4" cols="55"></textarea></label><label>Or exact taxon/lineage name <input name="taxon"></label><label>Gene of interest FASTA <input name="query" type="file" required></label></fieldset><fieldset><legend>Analysis options</legend><label>Flanking genes per side <input type="number" name="flank" min="0" max="500" value="15"></label><label>Homology analysis scope <select name="scope"><option>auto</option><option>local</option><option>global</option></select></label><small>auto uses the engine preferred scope; local clusters extracted GOI-context proteins; global clusters all prepared genome proteins and projects memberships onto contexts. Runtime logs report the resolved scope.</small><label>Family tool <select name="tool">%TOOLS%</select></label><label>OrthoMCL search backend <select name="ortho_search"><option>diamond</option><option>blastp</option></select></label><fieldset><legend>Flank family coloring</legend><label>Palette <select name="color_mode"><option>distinct</option><option>palette</option><option>colorblind</option><option>auto</option><option>custom</option><option>none</option></select></label><label>Selection <select name="color_selection"><option>auto</option><option>threshold</option><option>top</option><option>all</option><option>custom</option><option>none</option></select></label><label>Color strategy <select name="color_strategy"><option>frequency</option><option>adjacency</option></select></label><label>Frequency threshold denominator (ranking by distinct genomes) <select name="color_frequency_unit"><option>genome</option><option>region</option><option>all-genomes</option></select></label><label>Genome denominator <select name="genome_frequency_denominator"><option>represented</option><option>all</option></select></label><label>Legacy minimum frequency (%) <input name="min_family_color_frequency" type="number" min="0" max="100" step="any" value="0"></label><label>Minimum distinct genes <input name="min_color_gene_count" type="number" min="0" step="1" value="2"></label><label>Minimum regions <input name="min_color_region_count" type="number" min="0" step="1" value="0"></label><label>Minimum genomes <input name="min_color_genome_count" type="number" min="0" step="1" value="0"></label><label>Minimum region percentage <input name="min_color_region_percent" type="number" min="0" max="100" step="any" value="0"></label><label>Minimum genome percentage <input name="min_color_genome_percent" type="number" min="0" max="100" step="any" value="0"></label><label>Maximum ordinary colors (0 = unlimited except auto) <input name="max_colored_families" type="number" min="0" step="1" value="30"></label><label><input type="checkbox" name="color_singletons" value="true"> Color singleton flank families</label><label>Highlight gene names / IDs (comma separated) <input name="highlight_genes"></label><label>Highlight family IDs <input name="highlight_families"></label><label>Explicit family colors (optional TSV upload) <input type="file" name="family_colors"></label><label>Legend labels <select name="legend_label"><option>counts</option><option>family</option><option>gene</option><option>product</option></select></label><label><input type="checkbox" name="legend_function" value="true"> Show each protein family function in the legend</label><label>Legend <select name="legend"><option>all</option><option>separate</option><option>none</option></select></label><small>Thresholds combine with AND. Highlights and explicit family colors bypass ordinary limits. The colorblind palette has at most eight colors.</small></fieldset><label>GOI identity (%) <input type="number" name="identity" min="1" max="100" value="40"></label><label>GOI dual coverage (%) <input type="number" name="coverage" min="1" max="100" value="80"></label><label>Functional annotation <select name="functional"><option>none</option><option>arg</option><option>vf</option><option>all</option></select></label><label>ARG backend <select name="arg_tool"><option value="amrg">AMRG_TOOL (default)</option><option value="amrfinder">NCBI AMRFinderPlus (ARG alternative)</option><option value="none">No ARG caller</option></select></label><label>Functional scope <select name="functional_scope"><option>local</option><option>global</option></select></label><label>Tree <select name="tree"><option>none</option><option value="iqtree2">Native IQ-TREE2</option><option value="pubautotree">pubAutoTree</option><option value="import">Import Newick</option><option value="similarity">Context similarity dendrogram</option></select></label><label>Newick tree (import only) <input type="file" name="tree_file"></label><fieldset><legend>Native IQ-TREE2 settings</legend><label>Sequence <select name="native_tree_sequence"><option value="">Config default</option><option>protein</option><option>nucleotide</option></select></label><label>Alignment <select name="native_tree_alignment"><option value="">Config default</option><option>mafft</option><option>muscle</option><option>codon</option></select></label><label>Model <input name="native_tree_model" placeholder="MFP"></label><label>Ultrafast bootstrap <input name="native_tree_bootstrap" type="number" min="0" placeholder="0 or >=1000"></label></fieldset><fieldset><legend>pubAutoTree settings</legend><label>pubAutoTree method <select name="pubautotree_method"><option value="">core (default)</option><option value="core">core</option><option value="marker">marker</option><option value="tani">tani</option></select></label><label>Core sequence <select name="tree_sequence"><option value="">Profile/default</option><option value="protein">protein</option><option value="nucleotide">nucleotide</option></select></label><label>Core alignment sites <select name="tree_sites"><option value="">Profile/default</option><option value="all">all</option><option value="snp">snp</option></select></label><label>Recombination filter <select name="tree_recombination"><option value="">Profile/default</option><option value="none">none</option><option value="clonalframeml">clonalframeml</option></select></label><label>Model selection <select name="tree_model_selection"><option value="">Profile/default</option><option value="custom">custom</option><option value="modelfinder">modelfinder</option><option value="modeltest-ng">modeltest-ng</option><option value="jmodeltest">jmodeltest</option><option value="prottest">prottest</option><option value="jmodeltest-prottest">jmodeltest-prottest</option></select></label><label>Core alignment <select name="tree_alignment"><option value="">Profile/default</option><option value="muscle">muscle</option><option value="mafft">mafft</option><option value="codon">codon</option></select></label><label>Displayed tree <select name="tree_display"><option value="">Profile/default</option><option value="original">original</option><option value="filtered">filtered</option></select></label><label>GTDB taxonomy <select name="tree_taxonomy"><option value="">Profile/default</option><option value="yes">yes</option><option value="no">no</option></select></label><label>Additional GTDB tree <select name="tree_marker_infer"><option value="">Profile/default</option><option value="yes">yes</option><option value="no">no</option></select></label><label>Additional pubAutoTree methods (comma-separated core,marker,tani) <input name="pubautotree_additional_methods" placeholder="marker,tani"></label><label>Custom tree model <input name="tree_model" placeholder="auto, LG+G, GTR+G"></label><small>Core options only apply to core method; marker uses protein; tANI uses neither alignment nor substitution model. Leave unrelated options at default.</small></fieldset><label>Core tree family source <select name="tree_family_source"><option>auto</option><option>shared</option><option>independent</option></select><small>Auto uses the selected Gcluster engine; shared requires matching global families; independent still reuses annotation.</small></label><label>Core tree family engine <select name="tree_cluster_tool">%TREE_TOOLS%</select></label><label>Core gene occupancy (%) <input name="core_percent" type="number" min="1" max="100" step="1" value="95"></label><label>Sort <select name="sort"><option>auto</option><option>genome</option><option>phylogeny</option><option>similarity</option><option>frequency</option><option>reference</option><option>custom</option></select></label><label>Reference region ID <input name="reference_region" placeholder="R00000001"></label><label>Custom order (one region ID per line)<textarea name="custom_order"></textarea></label><label>Similarity method <select name="similarity_method">%METHODS%</select></label><label>Similarity scope <select name="similarity_scope"><option value="representatives">One representative per GCT (includes partial contexts)</option><option value="complete-regions">Complete regions only (legacy)</option></select></label><label>Similarity ordering <select name="similarity_order"><option value="mean">Mean similarity, high to low</option><option value="cluster">Average-linkage clustering order</option></select></label><label>Independent metrics <input name="similarity_statistics" value="composition,structure" size="45"><small>Comma-separated composition,structure,nucleotide,protein,hybrid; or all/selected</small></label><label>Similarity output <select name="similarity_output"><option>auto</option><option>full</option><option>summary</option></select></label><label>Display mode <select name="display_mode"><option value="auto">Auto / use collapse</option><option value="all">All individual regions</option><option value="representatives">All GCT representatives</option><option value="top">Top abundant GCT representatives</option></select></label><label>Top GCT count <input name="display_top" type="number" min="1" value="20"></label><label>Separate GCT overview limit (0 = all) <input name="gct_limit" type="number" min="0" value="50"></label><label>Similarity tree rows <select name="similarity_tree_display"><option value="representatives">GCT representatives</option><option value="all">All member regions</option></select></label><label>Collapse <select name="collapse"><option>auto</option><option>structure</option><option>none</option><option>composition</option><option>sequence</option><option>approximate</option></select></label><label>Approximate collapse similarity (0–1) <input name="threshold" type="number" min="0.01" max="1" step="0.01" value="0.95"></label></fieldset><button>Submit job</button></form><p><small>Bookmark the resulting private job URL. This trusted-user prototype must not be deployed anonymously on the public Internet.</small></p>'''
FORM=FORM.replace('%TREE_TOOLS%', ''.join(f'<option value="{k}">{html.escape(ENGINES[k].label if k!="auto" else "auto (same as family tool)")}</option>' for k in WEB_TREE_TOOLS))
TOOLS=tuple(k for k,e in ENGINES.items() if e.web)
def unpack(data,dest,limit):
    import io, stat
    with zipfile.ZipFile(io.BytesIO(data)) as z:
        infos=[x for x in z.infolist() if not x.is_dir() and not x.filename.startswith('__MACOSX/') and not Path(x.filename).name.startswith('.')]
        if not infos or len(infos)>10000 or sum(x.file_size for x in infos)>limit: raise ValueError('Invalid ZIP or expanded size exceeds limit')
        dest.mkdir(); seen=set()
        for x in infos:
            name=Path(x.filename).name
            if not name or name in seen or '\\' in x.filename or Path(x.filename).is_absolute() or '..' in Path(x.filename).parts or stat.S_ISLNK(x.external_attr>>16): raise ValueError('Unsafe ZIP path or duplicate genome basename')
            seen.add(name)
            with z.open(x) as src,(dest/name).open('wb') as dst: shutil.copyfileobj(src,dst)

def serve(a):
    if a.threads<1 or a.max_upload_mb<1 or a.max_queued_jobs<1: raise ValueError('Invalid server limits')
    if a.host not in ('127.0.0.1','localhost'): raise ValueError('Bind to loopback and use an authenticated TLS reverse proxy for remote access')
    slots=threading.BoundedSemaphore(a.max_queued_jobs); zip_lock=threading.Lock()
    root=a.jobs.resolve(); root.mkdir(parents=True,exist_ok=True); pool=ThreadPoolExecutor(max_workers=1); limit=a.max_upload_mb*1024*1024
    class Handler(BaseHTTPRequestHandler):
        def reply(self,code,body,typ='text/html; charset=utf-8'):
            b=body.encode() if isinstance(body,str) else body; self.send_response(code); self.send_header('Content-Type',typ); self.send_header('Content-Length',str(len(b))); self.send_header('X-Content-Type-Options','nosniff'); self.send_header('Referrer-Policy','no-referrer'); self.send_header('Cache-Control','no-store'); self.end_headers(); self.wfile.write(b)
        def do_GET(self):
            path=unquote(urlsplit(self.path).path)
            if path=='/': return self.reply(200,FORM.replace('%TOOLS%',''.join(f'<option value="{x}">{html.escape(ENGINES[x].label)} ({"/".join(ENGINES[x].scopes)})</option>' for x in TOOLS)).replace('%METHODS%',''.join(f'<option>{html.escape(x)}</option>' for x in METHODS)))
            m=re.fullmatch(r'/job/([0-9a-f]{32})(?:/(.*))?',path)
            if not m: return self.reply(404,'Not found')
            job=root/m[1]; suffix=m[2] or ''; result=job/'result'; status=result/'00_Project'/'status.json'
            if not job.is_dir(): return self.reply(404,'Unknown job')
            if not suffix:
                try: st=json.loads(status.read_text())
                except Exception: st={'stage':'queued'}
                if (job/'job_error.txt').is_file() and st['stage']!='completed': st={'stage':'failed','error':'Analysis failed; contact the administrator with the job ID'}
                links='<p><a href="result/10_Report/index.html">Open report</a></p><p><a href="download.zip">Download results</a></p>' if st['stage']=='completed' else ''
                refresh='<meta http-equiv="refresh" content="10">' if st['stage'] not in ('completed','failed') else ''
                return self.reply(200,f'<!doctype html>{refresh}<meta charset="utf-8"><h1>Gcluster job {m[1]}</h1><pre>{html.escape(json.dumps(st,indent=2))}</pre>{links}<a href="/">New job</a>')
            if not status.exists() or json.loads(status.read_text()).get('stage')!='completed': return self.reply(409,'Results not complete')
            if suffix=='download.zip':
                dest=job/'download.zip'
                # Build once; exclude internal configuration, logs, and original input paths.
                with zip_lock:
                    if not dest.exists():
                        tmp=job/('download-'+uuid.uuid4().hex+'.zip')
                        with zipfile.ZipFile(tmp,'w',zipfile.ZIP_DEFLATED) as z:
                            for p in result.rglob('*'):
                                if p.is_file() and not p.is_symlink() and p.relative_to(result).parts[0] not in ('00_Project','01_Genomes'): z.write(p,p.relative_to(result))
                        os.replace(tmp,dest)
                p=dest
            else:
                if not suffix.startswith('result/'): return self.reply(404,'Not found')
                rel=Path(suffix[len('result/'):]); p=(result/rel).resolve()
                if result.resolve() not in p.parents or not rel.parts or rel.parts[0] not in ('10_Report','09_Figures','08_Statistics','06_Similarity','07_Context_Types','02_Interested_Gene','03_Genomic_Context','04_Gene_Families','05_Phylogeny','11_Functional_Annotation') or not p.is_file(): return self.reply(404,'Not found')
            self.send_response(200); self.send_header('Content-Type',mimetypes.guess_type(p.name)[0] or 'application/octet-stream'); self.send_header('Content-Length',str(p.stat().st_size)); self.send_header('X-Content-Type-Options','nosniff'); self.send_header('Referrer-Policy','no-referrer'); self.send_header('Cache-Control','no-store'); self.end_headers()
            with p.open('rb') as f: shutil.copyfileobj(f,self.wfile)
        def do_POST(self):
            if self.path!='/submit': return self.reply(404,'Not found')
            job=None; reserved=False
            try:
                if not slots.acquire(blocking=False): return self.reply(429,'Job queue full; retry later')
                reserved=True
                size=int(self.headers.get('Content-Length','0')); typ=self.headers.get('Content-Type','')
                if size<=0 or size>limit or not typ.startswith('multipart/form-data'): raise ValueError('Invalid upload or size limit exceeded')
                msg=BytesParser(policy=default).parsebytes(('Content-Type: '+typ+'\r\nMIME-Version: 1.0\r\n\r\n').encode()+self.rfile.read(size)); fields={}
                for part in msg.iter_parts(): fields[part.get_param('name',header='content-disposition')]=part.get_payload(decode=True)
                text=lambda k,d='':fields.get(k,d.encode()).decode('utf-8').strip()
                if not fields.get('query'): raise ValueError('Query FASTA required')
                jid=uuid.uuid4().hex; job=root/jid; job.mkdir(mode=0o700); query=job/'query.fasta'; query.write_bytes(fields['query']); args=[]
                if fields.get('genomes'): unpack(fields['genomes'],job/'genomes',limit*4); args+=['-d',str(job/'genomes')]
                if text('accessions'):
                    accessions=text('accessions').splitlines()
                    if len(accessions)>10000 or any(not re.fullmatch(r'GC[AF]_\d+\.\d+',x.strip()) for x in accessions): raise ValueError('Use versioned assembly accession per line')
                    (job/'accessions.txt').write_text('\n'.join(x.strip() for x in accessions)); args+=['--accessions',str(job/'accessions.txt')]
                if text('taxon'): args+=['--taxon',text('taxon')]
                if not args: raise ValueError('Genome inputs required')
                resolve_scope(text('tool','mmseqs2'),text('scope','auto'))
                for key,allowed,flag,defaultval in [('functional',('none','arg','vf','all'),'--functional-annotation','none'),('arg_tool',('amrg','amrfinder','none'),'--arg-tool','amrg'),('functional_scope',('local','global'),'--functional-scope','local'),('ortho_search',('blastp','diamond'),'--orthomcl-search','diamond'),('color_mode',('palette','auto','none','custom','distinct','colorblind'),'--color-mode','distinct'),('scope',('auto','local','global'),'--cluster-scope','auto'),('tool',TOOLS,'--cluster-tool','mmseqs2'),('tree',('none','core','iqtree2','pubautotree','import','similarity','marker','ani'),'--tree','none'),('tree_family_source',('auto','shared','independent'),'--tree-family-source','auto'),('tree_cluster_tool',WEB_TREE_TOOLS,'--tree-cluster-tool','auto'),('sort',('auto','genome','phylogeny','similarity','frequency','reference','custom'),'--sort','auto'),('collapse',('auto','none','structure','composition','sequence','approximate'),'--collapse','auto'),('similarity_method',METHODS,'--similarity-method','structure'),('similarity_output',('auto','full','summary'),'--similarity-output','auto'),
                    ('similarity_scope',('representatives','complete-regions'),'--similarity-scope','representatives'),
                    ('similarity_order',('mean','cluster'),'--similarity-order','mean'),
                    ('display_mode',('auto','all','representatives','top'),'--display-mode','auto'),
                    ('similarity_tree_display',('representatives','all'),'--similarity-tree-display','representatives')]:
                    v=text(key,defaultval)
                    if v not in allowed: raise ValueError('Invalid '+key)
                    args.extend([flag,v])
                for k,lo,hi,d,flag in [('flank',0,500,'15','--flank-genes'),('core_percent',1,100,'95','--core-percent'),('identity',1,100,'40','--identity'),('coverage',1,100,'80','--query-coverage'),('display_top',1,100000,'20','--display-top'),('gct_limit',0,100000,'50','--gct-limit')]:
                    v=int(text(k,d));
                    if not lo<=v<=hi: raise ValueError('Invalid '+k)
                    args.extend([flag,str(v)])
                    if k=='coverage': args.extend(['--subject-coverage',str(v),'--partial-coverage',str(min(v,30))])
                for k in ('color_selection','color_strategy','color_frequency_unit','genome_frequency_denominator','min_family_color_frequency','min_color_gene_count','min_color_region_count','min_color_genome_count','min_color_region_percent','min_color_genome_percent','max_colored_families','highlight_genes','highlight_families','legend','legend_label'):
                    if text(k): args.extend(['--'+k.replace('_','-'),text(k)])
                if text('color_singletons'): args.append('--color-singletons')
                if text('legend_function').lower() in ('1','true','yes','on'): args.append('--legend-function')
                if fields.get('family_colors'):
                    if len(fields['family_colors'])>1024*1024: raise ValueError('Family color TSV exceeds 1 MiB')
                    (job/'family_colors.tsv').write_bytes(fields['family_colors']); args.extend(['--family-colors',str(job/'family_colors.tsv')])
                from gcluster.phylogeny.pubautotree import OPTION_CHOICES,effective_settings
                from gcluster.cli.arguments import parser,validate
                for k,choices in OPTION_CHOICES.items():
                    v=text(k)
                    if v:
                        if v not in choices: raise ValueError('Invalid '+k)
                        args.extend(['--'+k.replace('_','-'),v])
                from gcluster.phylogeny.native import FIELDS,settings as native_settings
                for k in FIELDS:
                    if text(k): args.extend(['--'+k.replace('_','-'),text(k)])
                if fields.get('tree_file'):
                    if text('tree')!='import': raise ValueError('Select import to upload a Newick tree')
                    (job/'input_tree.nwk').write_bytes(fields['tree_file']); args.extend(['--tree-file',str(job/'input_tree.nwk')])
                if text('tree_model'): args.extend(['--tree-model',text('tree_model')])
                if text('pubautotree_additional_methods'): args.extend(['--pubautotree-additional-methods',text('pubautotree_additional_methods')])
                metrics=text('similarity_statistics','composition,structure')
                if metrics not in ('all','selected') and (not metrics or not set(metrics.split(',')) <= {'composition','structure','nucleotide','protein','hybrid'}): raise ValueError('Invalid independent metrics')
                args+=['--similarity-statistics',metrics]
                if text('sort')=='reference':
                    ref=text('reference_region')
                    if not re.fullmatch(r'R[0-9]+',ref): raise ValueError('Reference region ID required')
                    args+=['--reference-region',ref]
                if text('sort')=='custom':
                    ids=text('custom_order').splitlines()
                    if not ids or any(not re.fullmatch(r'R[0-9]+',v.strip()) for v in ids): raise ValueError('Custom order requires region IDs')
                    (job/'custom_order.txt').write_text('\n'.join(v.strip() for v in ids));args+=['--custom-order',str(job/'custom_order.txt')]
                threshold=float(text('threshold','0.95'))
                if not 0<threshold<=1: raise ValueError('Invalid threshold')
                args.extend(['--collapse-threshold',str(threshold)])
                try:
                    candidate=parser().parse_args(['run','-db',str(query),'-o',str(job/'result'),'-t',str(a.threads),'--config',str(a.config),*args])
                except SystemExit: raise ValueError('Invalid analysis options')
                validate(candidate)
                from gcluster.core.common import config
                cfg=config(a.config)
                native_settings(candidate,cfg)
                if candidate.tree=='pubautotree':
                    from gcluster.phylogeny.pubautotree import tree_runs
                    for _,b in tree_runs(candidate): effective_settings(cfg,b)
                from gcluster.homology.shared_families import plan
                plan(candidate,cfg)
                def jobrun():
                    try:
                        with (job/'job.log').open('w') as f:
                            ret=subprocess.run([sys.executable,str(ROOT/'bin'/'gcluster_cli.py'),'run','-db',str(query),'-o',str(job/'result'),'-t',str(a.threads),'--config',str(a.config),*args],stdout=f,stderr=subprocess.STDOUT)
                        if ret.returncode: (job/'job_error.txt').write_text('Analysis failed; inspect server-side job.log')
                    except Exception as e: (job/'job_error.txt').write_text(str(e))
                    finally: slots.release()
                pool.submit(jobrun); reserved=False; self.send_response(303); self.send_header('Location',f'/job/{jid}/'); self.end_headers()
            except Exception as e:
                if reserved: slots.release()
                if reserved and job and job.is_dir(): shutil.rmtree(job)
                self.reply(400,'<p>'+html.escape(str(e))+'</p><a href="/">Back</a>')
    print(f'Gcluster web server: http://{a.host}:{a.port} (trusted users only)',flush=True)
    server=ThreadingHTTPServer((a.host,a.port),Handler)
    try: server.serve_forever()
    finally: server.server_close(); pool.shutdown(wait=True)
