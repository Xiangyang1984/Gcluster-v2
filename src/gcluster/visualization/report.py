"""Write portable offline HTML pages containing only their page data."""
import json
from pathlib import Path
from gcluster.core.common import ROOT

def write_report(db,out,a,groups,load_region,payload):
    # For file:// offline access, embed JSON; for huge datasets partition page files and viewer still loads selected page only.
    template=(ROOT/'src'/'gcluster'/'visualization'/'assets'/'viewer.html').read_text().replace('__GCLUSTER_CSS__',(ROOT/'src'/'gcluster'/'visualization'/'assets'/'viewer.css').read_text()).replace('__GCLUSTER_JS__',(ROOT/'src'/'gcluster'/'visualization'/'assets'/'viewer.js').read_text()); summary=out.parent/'10_Report'; summary.mkdir(exist_ok=True); files=[]
    # Each offline HTML page contains at most 250 member regions (or the configured page size if smaller groups).
    # Chunk large groups without losing members or changing statistical counts.
    batches=[]; current=[]; size=0; member_limit=max(250,a.page_size)
    for group in groups:
        for j in range(0,len(group),member_limit):
            part=group[j:j+member_limit]
            if current and (len(current)>=a.page_size or size+len(part)>member_limit): batches.append(current); current=[]; size=0
            current.append(part); size+=len(part)
    if current or not batches: batches.append(current)
    for i,batch in enumerate(batches):
        name=f'page_{i+1:04d}.html'; files.append(name); chunk=dict(payload); chunk['groups']=[[load_region(rid) for rid in group] for group in batch];
        for group in chunk['groups']:
            for region in group:
                for feature in region['features']:
                    gene=db.get('gene',feature['gene']); feature['aa']=gene['aa']; feature['nt']=gene['nt']
                region['sequence']=db.get('region',region['id'])['seq']
        chunk['page']=i+1; chunk['pages']=len(batches); js=json.dumps(chunk,ensure_ascii=False).replace('<','\\u003c'); (summary/name).write_text(template.replace('__GCLUSTER_DATA__',js),encoding='utf-8')
        for group in chunk['groups']:
            for region in group:
                for feature in region['features']: feature.pop('aa',None); feature.pop('nt',None)
                region.pop('sequence',None)
    tree_status=out.parent/'05_Phylogeny'/'tree_runs.json'
    # Replots may stage figures in a temporary directory; use the project's root.
    if not tree_status.is_file(): tree_status=Path(a.out)/'05_Phylogeny'/'tree_runs.json'
    tree_notice=''
    if getattr(a,'tree',None)=='similarity':
        from html import escape
        tree_notice='<p>Selected tree: context similarity dendrogram (not host phylogeny). <a href="../06_Similarity/context_tree_status.tsv">Tree availability by GOI</a>.</p>'
        for row in payload.get('context_tree_status',[]):
            if row['status']=='unavailable': tree_notice+='<p>Context tree unavailable ('+escape(row['target'])+'): '+escape(row['reason'])+'</p>'
    if tree_status.is_file():
        from html import escape
        for t in json.loads(tree_status.read_text()):
            if t.get('status')=='unavailable': tree_notice+='<p>Tree unavailable ('+escape(t.get('method',''))+'): '+escape(t.get('reason',''))+'</p>'
    (summary/'index.html').write_text('<!doctype html><meta charset="utf-8"><title>Gcluster report</title><h1>Gcluster v3 report</h1><p>Open a page to inspect context rows, member genomes and gene export commands. Collapsed rows show representatives; expand all members to inspect individual functional annotations.</p>'+tree_notice+('<p><a href="../09_Figures/Gcluster_phylogeny.svg">Tree + genomic context</a></p>' if (out/'Gcluster_phylogeny.svg').is_file() else '')+('<p><a href="../09_Figures/gene_family_legend.svg">Family legend</a></p>' if (out/'gene_family_legend.svg').is_file() else '')+('<p><a href="../11_Functional_Annotation/functional_hits.tsv">ARG/VF reference matches</a> · <a href="../11_Functional_Annotation/region_functional_summary.tsv">Context functional summary</a></p>' if (out.parent/'11_Functional_Annotation').is_dir() or getattr(a,'functional_annotation','none')!='none' else '')+'<p><a href="../09_Figures/gene_family_colors.tsv">All flank family counts and colors (TSV)</a> · <a href="../09_Figures/family_functions.tsv">Flank family function annotations (TSV)</a> · <a href="../09_Figures/flank_family_genome_prevalence.tsv">Flank family genome ranks (TSV)</a> · <a href="../09_Figures/family_frequency.svg">Family frequencies</a> · <a href="../09_Figures/similarity_distribution.svg">Similarity distribution</a></p><p><a href="../02_Interested_Gene/GOI_distribution_summary.tsv">GOI summary TSV</a> · <a href="../07_Context_Types/GCT_statistics.tsv">Context types TSV</a> · <a href="../06_Similarity/region_similarity_summary.tsv">Similarity summary TSV</a></p>'+''.join(f'<p><a href="../09_Figures/{p.name}">{p.stem}</a></p>' for p in sorted(out.glob('*.svg')) if 'heatmap' in p.name or 'Gcluster_similarity_' in p.name or 'similarity_distribution_' in p.name or p.name in ('family_frequency_distribution.svg','Gcluster_GCT_representatives.svg') or p.name.startswith('Gcluster_phylogeny_'))+''.join(f'<p><a href="{f}">{f}</a></p>' for f in files),encoding='utf-8')
