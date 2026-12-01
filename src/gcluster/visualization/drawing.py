"""SVG gene arrows, shared styles, phylogeny and statistical graphics."""
from html import escape
from gcluster.core.common import read_tsv
from gcluster.visualization.colors import feature_style
def annotate_feature(db, row):
    gene = db.get('gene', row['gene'])
    return {**dict(row), 'functional':[dict(x) for x in db.rows('functional',gene=row['gene'])], **{k: gene[k] for k in ('locus','product','feature_type','gene_name','partial')}}


def label_text(f, style):
    mode=style['GENE_LABEL_MODE']
    if mode=='locus': return f['locus'] or f['gene']
    if mode=='gene': return f['gene_name'] or f['locus'] or f['gene']
    return f[mode] or f['gene']


def arrow_svg(f, x, y, colors, style):
    s,e=x(f['start']),x(f['end'])
    half=style['ARROW_HEIGHT']/2
    tip=min(style['ARROW_TIP'],(e-s)*.4)
    if f['strand']==1:
        pts=f'{s},{y-half} {e-tip},{y-half} {e},{y} {e-tip},{y+half} {s},{y+half}'
    else:
        pts=f'{e},{y-half} {s+tip},{y-half} {s},{y} {s+tip},{y+half} {e},{y+half}'
    fill,border,label_color=feature_style(f,colors,style)
    text=escape(f['gene']+' '+f['family']+' '+f['product'])
    result=f'<polygon points="{pts}" fill="{fill}" stroke="{border}" stroke-width="{style["GOI_BORDER_WIDTH"] if f["position"]==0 else style["CDS_BORDER_WIDTH"]}"><title>{text}</title></polygon>'
    if style['SHOW_GENE_LABELS']:
        label=escape(label_text(f,style))
        lx,ly=(s+e)/2,y-half-style["GENE_LABEL_OFFSET"]
        result+=f'<text x="{lx}" y="{ly}" transform="rotate({style["GENE_LABEL_ROTATION"]} {lx} {ly})" text-anchor="middle" font-size="{style["GENE_LABEL_SIZE"]}" fill="{label_color}">{label}</text>'
    # A separate marker below the arrow preserves the homolog-family fill.
    for i,k in enumerate(sorted({r['kind'] for r in f.get('functional',[])})):
        c=style[k+'_MARKER_COLOR']; cx=(s+e)/2+(i-.5)*8
        result+=f'<circle class="functional-marker" cx="{cx}" cy="{y+half+5}" r="3" fill="{c}"><title>{k} reference match</title></circle>'
    return result


def svg_open(w,h,style):
    weight="bold" if style["FONT_STYLE"]=="bold" else "normal"
    font_style="italic" if style["FONT_STYLE"]=="italic" else "normal"
    return f'<svg xmlns="http://www.w3.org/2000/svg" width="{w}" height="{h}" viewBox="0 0 {w} {h}"><rect width="100%" height="100%" fill="{style["BACKGROUND_COLOR"]}"/><g font-family="{escape(style["FONT_FAMILY"],quote=True)}" font-size="{style["GENOME_LABEL_SIZE"]}" font-weight="{weight}" font-style="{font_style}" fill="{style["GENOME_NAME_COLOR"]}">'



def tree_context_svg(db,path,tree_path,colors,style,data_root,embed_legend=True):
    from Bio import Phylo
    from collections import defaultdict
    tr=Phylo.read(tree_path,'newick'); leaves=tr.get_terminals(); groups=defaultdict(list)
    for r in db.rows('region'): groups[r['genome']].append(r['id'])
    names=dict(db.select('genome','id name')); states=defaultdict(list)
    for h in db.rows('hit'): states[db.get('gene',h['gene'])['genome']].append(h['status'])
    for r in read_tsv(data_root/'02_Interested_Gene'/'GOI_distribution.tsv'): states[r['genome']].append(r['status'])
    nrows=sum(max(1,len(groups[l.name])) for l in leaves)
    if nrows>5000:
        (path.parent/'tree_display_note.txt').write_text('Combined SVG omitted for >5000 rows. Use the Newick file and phylogeny-ordered context pages.\n'); return
    byleaf={}; rows=[]; y=45
    for l in leaves:
        ys=[]
        for rid in groups[l.name] or [None]: ys.append(y); rows.append((l.name,rid,y)); y+=style['ROW_HEIGHT']
        byleaf[l]=(ys[0]+ys[-1])/2
    # cladogram topology only (explicitly not branch lengths); iterative postorder handles deep trees
    depth={tr.root:0}; stack=[tr.root]; preorder=[]
    while stack:
        cl=stack.pop(); preorder.append(cl)
        for ch in cl.clades: depth[ch]=depth[cl]+1; stack.append(ch)
    maxd=max(depth.values()) or 1; xpos={cl:12+200*d/maxd for cl,d in depth.items()}; ypos=dict(byleaf)
    for cl in reversed(preorder):
        if cl.clades: ypos[cl]=(min(ypos[ch] for ch in cl.clades)+max(ypos[ch] for ch in cl.clades))/2
    allf=[]; bounds=[0,1]
    for g,rid,yy in rows:
        fs=[annotate_feature(db,f) for f in db.region_features(rid)] if rid else []
        allf.append(fs)
        for f in fs: bounds.extend([f['start'],f['end']])
    lo,hi=min(bounds),max(bounds); xx=lambda v:460+820*(v-lo)/(hi-lo)
    legend=''; h=y+20
    if embed_legend:
        from gcluster.visualization.legend import entries,layout
        extra,legend=layout(entries((f for fs in allf for f in fs),colors,style),1320,style,h); h+=extra
    out=[svg_open(1320,h,style),'<text x="10" y="17">Host phylogeny (topology; branch lengths not to scale) and genomic contexts</text>']
    for cl in preorder:
        if cl.clades:
            ys=[ypos[ch] for ch in cl.clades]; out.append(f'<path d="M{xpos[cl]} {min(ys)} V{max(ys)}" stroke="#555" fill="none"/>')
            for ch in cl.clades: out.append(f'<path d="M{xpos[cl]} {ypos[ch]} H{xpos[ch]}" stroke="#555" fill="none"/>')
        else: out.append(f'<path d="M{xpos[cl]} {ypos[cl]} H225" stroke="#aaa" stroke-dasharray="2 2"/>')
    for (g,rid,yy),fs in zip(rows,allf):
        if rid: label=names[g]+' / '+rid
        else: label=names[g]+' / '+('positive (not displayed)' if 'positive' in states[g] else 'uncertain' if 'uncertain' in states[g] else 'not detected')
        out.append(f'<text x="235" y="{yy+4}">{escape(label[:35])}<title>{escape(label)}</title></text>')
        out.extend(arrow_svg(f,xx,yy,colors,style) for f in fs)
    path.write_text(''.join(out)+legend+'</g></svg>')

def stat_figures(out,data_root,similarity_root=None,colors=None):
    def bars(path,title,rows):
        rows=list(rows); h=max(95,55+25*len(rows)); parts=[f'<svg xmlns="http://www.w3.org/2000/svg" width="940" height="{h}" viewBox="0 0 940 {h}"><rect width="100%" height="100%" fill="white"/><g font-family="sans-serif" font-size="12" fill="#202b35"><text x="10" y="20" font-size="16">{escape(title)}</text>']
        if not rows: parts.append('<text x="10" y="60">No comparable observations</text>')
        for i,(name,v) in enumerate(rows):
            y=43+25*i; parts.append(f'<text x="10" y="{y+12}">{escape(name[:40])}<title>{escape(name)}</title></text><rect x="280" y="{y}" width="600" height="15" fill="#eee"/><rect x="280" y="{y}" width="{600*v}" height="15" fill="#447ca6"/><text x="885" y="{y+12}">{v*100:.1f}%</text>')
        path.write_text(''.join(parts)+'</g></svg>')
    stats=data_root/'08_Statistics'; sim=similarity_root or data_root/'06_Similarity';
    families=[r for r in colors.records.values() if r.get('flank_rank')] if colors is not None else []
    bars(out/'family_frequency.svg','Top 40 flank families by distinct genome count (all extracted contexts)',((r['family'],r['genome_percent']/100) for r in families[:40]))
    sr=list(read_tsv(sim/'region_similarity_distribution.tsv')) if (sim/'region_similarity_distribution.tsv').exists() else []
    bars(out/'similarity_distribution.svg','Pairwise similarity distribution (GCT representatives; partial contexts included)',((r['target']+' / '+str(round(100*float(r['bin_low'])))+'–'+str(round(100*float(r['bin_high'])))+'%',float(r['fraction'])) for r in sr if r['fraction']!=''))

    for metric in sorted((sim/'metrics').glob('*')):
        if not (metric/'region_similarity_distribution.tsv').is_file(): continue
        rows=read_tsv(metric/'region_similarity_distribution.tsv')
        bars(out/('similarity_distribution_'+metric.name+'.svg'),metric.name+' pairwise similarity distribution',((r['target']+' / '+str(round(100*float(r['bin_low'])))+'–'+str(round(100*float(r['bin_high'])))+'%',float(r['fraction'])) for r in rows if r['fraction']!=''))
