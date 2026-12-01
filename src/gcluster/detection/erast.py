"""Optional ERAST ranking workflow. Native upstream models are not bundled."""
from gcluster.core.common import tsv, json, os, Path
from Bio import SeqIO

def run_erast(out,runner,a):
    cfg=runner.cfg; home=cfg.get('ERAST_HOME'); model=cfg.get('ERAST_MODEL'); pfam=cfg.get('ERAST_PFAM_DB'); rerank=cfg.get('ERAST_RERANKER'); dest=out/'erast_candidates.tsv'
    if cfg.get('ERAST_ADAPTER'):
        runner.run([runner.exe('erast_adapter'),out/'query.faa',out/'proteins.faa',dest,a.threads],'erast_advisory'); return dest
    if not home or not model or not pfam: raise ValueError('Set ERAST_HOME, ERAST_MODEL and ERAST_PFAM_DB (or ERAST_ADAPTER)')
    scripts=Path(home).resolve()/'pipeline'; q=out/'query.faa'; t=out/'proteins.faa'; n=sum(1 for _ in SeqIO.parse(t,'fasta')); nq=sum(1 for _ in SeqIO.parse(q,'fasta'))
    # Current upstream predictor materializes dense query × target scores and sorted indices.
    if nq*n>a.erast_max_pairs: raise ValueError('ERAST dense ranking exceeds --erast-max-pairs; use smaller candidate dataset or external indexed adapter')
    wd=out/'erast'; wd.mkdir(); env=os.environ.copy(); env['OMP_NUM_THREADS']=str(a.threads); env['MKL_NUM_THREADS']=str(a.threads)
    py=runner.exe('erast_python')
    for key,src in [('q',q),('t',t)]:
        runner.run([py,scripts/'pfam_scan.py','-out',wd/(key+'.pfam.json'),'-outfmt','json',src,pfam],'erast_pfam_'+key,cwd=scripts,env=env)
        runner.run([py,scripts/'encode.py','--res_path',wd/(key+'.npy'),'--model_path',model,'--fa_path',src,'--mode','p'],'erast_encode_'+key,cwd=scripts,env=env)
    raw=wd/'predictions.jsonl'; runner.run([py,scripts/'predict.py','--fa_q',q,'--fa_t',t,'--emb_q',wd/'q.npy','--emb_t',wd/'t.npy','--pfam_q',wd/'q.pfam.json','--pfam_t',wd/'t.pfam.json','--out',raw,'--mode','p',*(['--reranker',rerank] if rerank else [])],'erast_predict',cwd=scripts,env=env)
    def rows():
        with raw.open() as f:
            for line in f:
                r=json.loads(line)
                if not isinstance(r.get('res'),list): raise ValueError('Unexpected ERAST JSONL result format')
                for rank,g in enumerate(r['res'][:a.erast_top],1): yield r['query'],g,rank
    tsv(dest,['reference','gene','rank'],rows());return dest
