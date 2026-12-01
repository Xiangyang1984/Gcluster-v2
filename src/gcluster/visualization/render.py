"""Visualization orchestration: group, assign styles, draw, then generate the report."""
from pathlib import Path
from html import escape
from gcluster.core.common import tsv,read_tsv
from gcluster.visualization.colors import family_styles
from gcluster.visualization.groups import display_groups
from gcluster.visualization.drawing import annotate_feature,arrow_svg,svg_open,stat_figures,tree_context_svg
from gcluster.visualization.report import write_report
from gcluster.visualization.legend import entries, layout, compact_legend

def render(db,out,a,order,tree_order,data_root=None,similarity_root=None):
    data_root=Path(data_root) if data_root else out.parent
    out.mkdir(parents=True,exist_ok=True)
    groups=display_groups(db,a,order,tree_order)
    colors,style=family_styles(db,a,out)
    names=dict(db.select('genome','id name'))
    def load_region(rid):
        raw=db.get('region',rid)
        r={k:raw[k] for k in ('id','genome','target','gct','left_missing','right_missing','anchor')}
        return {**r,'name':names[r['genome']],'features':[annotate_feature(db,x) for x in db.region_features(rid)]}
    # Keep collapsed groups intact in the canonical mapping; large groups are split into display batches.
    tsv(out/'display_groups.tsv',['representative','region'],((g[0],r) for g in groups for r in g))
    lo,hi=0,1
    for feature in db.select('feature','start end'):
        lo=min(lo,feature[0]); hi=max(hi,feature[1])
    scale=style["CONTEXT_WIDTH"]/(hi-lo)
    left=style["MARGIN_LEFT"]+style["GENOME_LABEL_WIDTH"]
    right=left+style["CONTEXT_WIDTH"]
    display_mode=getattr(a,'display_mode','auto') or 'auto'
    if display_mode=='all': default_title='All extracted target-gene context regions'
    elif display_mode=='representatives': default_title='All GCT representatives (one row per type; × indicates abundance)'
    elif display_mode=='top': default_title=f'Top {getattr(a,"display_top",20)} abundant GCT representatives'
    else: default_title='Gcluster — gene-centric genomic contexts (collapsed rows show representatives)'
    def svg(rows,title=None):
        title=title or default_title
        rows=[(load_region(g[0]),len(g)) for g in rows]
        w=right+style['MARGIN_RIGHT']; h=style['MARGIN_TOP']+style['MARGIN_BOTTOM']+style['ROW_HEIGHT']*max(1,len(rows))
        legend=""
        if getattr(a,"legend","all")=="all":
            extra,legend=layout(entries((f for r,_ in rows for f in r["features"]),colors,style),w,style,h)
            h+=extra
        x=lambda p:left+(p-lo)*scale
        parts=[svg_open(w,h,style),f'<text x="15" y="20">{escape(title)}</text>']
        for i,(r,count) in enumerate(rows):
            y=style['MARGIN_TOP']+i*style['ROW_HEIGHT']; label=r['name']+' / '+r['id']+(' ×'+str(count) if count>1 else '')+(' [partial]' if r['left_missing'] or r['right_missing'] else '')
            parts.append(f'<text x="{style["MARGIN_LEFT"]}" y="{y+style["GENOME_LABEL_OFFSET"]}">{escape(label[:42])}<title>{escape(label)}</title></text>')
            parts.append(f'<line x1="{left}" x2="{right}" y1="{y}" y2="{y}" stroke="{style["CONNECT_LINE_COLOR"]}"/>')
            parts.extend(arrow_svg(f,x,y,colors,style) for f in r['features'])
        return ''.join(parts)+legend+'</g></svg>'
    for i in range(0,max(1,len(groups)),a.page_size):
        (out/f'Gcluster_{i//a.page_size+1:04d}.svg').write_text(svg(groups[i:i+a.page_size]),encoding='utf-8')
    # Independent compact GCT overview; never alters the main display grouping.
    from collections import defaultdict
    gct_groups=defaultdict(list)
    for rid,target,gct in db.select('region','id target gct'):
        if gct: gct_groups[target,gct].append(rid)
    ranked=sorted(gct_groups,key=lambda k:(-len(gct_groups[k]),k))
    if ranked:
        limit=getattr(a,'gct_limit',50)
        chosen=ranked if limit==0 else ranked[:limit]
        rep_groups=[sorted(gct_groups[k]) for k in chosen]
        label='All' if limit==0 or limit>=len(ranked) else f'Top {len(chosen)}'
        (out/'Gcluster_GCT_representatives.svg').write_text(svg(rep_groups,f'{label} {len(chosen)}/{len(ranked)} GCTs by region count; one representative per type'),encoding='utf-8')
        tsv(out/'GCT_representative_display.tsv',['target','gct','representative','regions'],((t,g,min(gct_groups[t,g]),len(gct_groups[t,g])) for t,g in ranked))
    if getattr(a,'legend','all')!='none':
        # Complete project legend, independent of collapsed display rows.
        items=entries((annotate_feature(db,f) for f in db.rows('feature')),colors,style,all_families=True)
        h,legend=layout(items,1000,style)
        (out/'gene_family_legend.svg').write_text(svg_open(1000,h,style)+legend+'</g></svg>',encoding='utf-8')
    # Tree is provided as separate aligned ordering, not a fake tree on collapsed arbitrary rows.
    if tree_order: tsv(out/'phylogeny_display_order.tsv',['rank','genome','name'],((i+1,g,names[g]) for i,g in enumerate(tree_order)))
    sim=Path(similarity_root) if similarity_root else data_root/'06_Similarity'
    stat_figures(out,data_root,sim,colors=colors)
    from gcluster.visualization.family_figures import family_figures
    family_figures(db,out,colors,style)
    from gcluster.visualization.similarity_figures import heatmaps,context_trees
    heatmaps(out,sim,'',a.similarity_method)
    for other in sorted((sim/'metrics').glob('*')):
        if other.is_dir(): heatmaps(out,other,other.name+'_',other.name)
    context_trees(db,out,sim,colors,style,a.similarity_method,getattr(a,'legend','all')=='all',
                  getattr(a,'similarity_tree_display','representatives'))
    notes=[]
    for r in read_tsv(sim/'region_similarity_summary.tsv'):
        mode=r.get('mode','')
        if mode not in ('exact_weighted','exact_representative_pairwise'):
            notes.append(r['target']+': sampled/approximate similarity ordering; no exact dendrogram.')
        complete=int(r.get('complete_items',r.get('complete_regions',0)) or 0)
        partial=int(r.get('partial_items',0) or 0)
        if partial:
            notes.append(r['target']+f': {partial} partial context representatives included; comparisons use available context evidence and boundary status is retained.')
        if complete==0 and not partial: notes.append(r['target']+': no comparable contexts.')
    if not list(sim.glob('matrix_*.tsv')): notes.append('Selected metric has no full matrix; heatmap omitted (summary, cap or empty data).')
    if notes: (out/'similarity_figure_notes.txt').write_text('\n'.join(notes)+'\n')
    if tree_order: tree_context_svg(db,out/'Gcluster_phylogeny.svg',data_root/'05_Phylogeny'/'genome_tree.nwk',colors,style,data_root,embed_legend=getattr(a,'legend','all')=='all')
    for extra in sorted((data_root/'05_Phylogeny'/'additional').glob('*/genome_tree.nwk')):
        tree_context_svg(db,out/f'Gcluster_phylogeny_{extra.parent.name}.svg',extra,colors,style,data_root,embed_legend=getattr(a,'legend','all')=='all')
    payload={'colors':colors,'color_legend':compact_legend(colors,style),'style':style,'bounds':[lo,hi],
             'summary':list(read_tsv(data_root/'02_Interested_Gene'/'GOI_distribution_summary.tsv')),
             'sort':a.sort,'collapse':a.collapse,'display_mode':display_mode,
             'display_top':getattr(a,'display_top',20),'legend':getattr(a,'legend','all')}
    if getattr(a,'tree',None)=='similarity':
        payload['context_tree_status']=list(read_tsv(sim/'context_tree_status.tsv')) if (sim/'context_tree_status.tsv').is_file() else []
    write_report(db,out,a,groups,load_region,payload)
