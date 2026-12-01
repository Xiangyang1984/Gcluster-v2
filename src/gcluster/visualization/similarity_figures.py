"""Real context dendrograms and matrix plots; never substitute a host tree."""
from html import escape
from collections import defaultdict
from gcluster.core.common import read_tsv
from gcluster.visualization.drawing import svg_open,arrow_svg,annotate_feature
from gcluster.visualization.legend import entries,layout

def heatmaps(out,source,prefix,method):
    # Full matrix remains TSV. For a very large matrix render a deterministic subset in cluster order.
    order={r['region']:int(r['rank']) for r in read_tsv(source/'region_similarity_order.tsv')}
    for p in sorted(source.glob('matrix_*.tsv')):
        with p.open() as f:
            ids=f.readline().rstrip('\r\n').split('\t')[1:]
        ordered=sorted(ids,key=lambda r:order.get(r,10**12)); n=len(ordered)
        if not n: continue
        selected=ordered if n<=300 else [ordered[i*n//300] for i in range(300)]
        idx={r:i for i,r in enumerate(ids)}; keep=set(selected); vals={}
        for row in read_tsv(p):
            if row['region'] in keep: vals[row['region']]=[float(row[r]) for r in selected]
        size=max(4,min(20,650//len(selected))); grid=size*len(selected); w=grid+185; h=grid+120
        parts=[f'<svg xmlns="http://www.w3.org/2000/svg" width="{w}" height="{h}" viewBox="0 0 {w} {h}"><rect width="100%" height="100%" fill="white"/><g font-family="sans-serif" font-size="11"><text x="10" y="20">{escape(method)} similarity heatmap ({len(selected)}/{n} regions)</text><text x="10" y="36">Cluster order; values 0–1; deterministic subset if capped</text>']
        def color(v): return '#%02x%02x%02x'%(round(245-205*v),round(248-130*v),round(250-65*v))
        for i,r in enumerate(selected):
            for j,v in enumerate(vals[r]): parts.append(f'<rect x="{70+j*size}" y="{50+i*size}" width="{size}" height="{size}" fill="{color(v)}"><title>{escape(r)} / {escape(selected[j])}: {v:.4f}</title></rect>')
            if len(selected)<=25: parts.append(f'<text x="2" y="{50+i*size+size*.75}" font-size="8">{escape(r)}</text>')
        for i in range(11):parts.append(f'<rect x="{70+i*20}" y="{65+grid}" width="20" height="13" fill="{color(i/10)}"/>')
        parts.append(f'<text x="70" y="{93+grid}">0</text><text x="275" y="{93+grid}">1</text></g></svg>')
        (out/f'{prefix}heatmap_{p.stem[7:]}.svg').write_text(''.join(parts))

def context_trees(db,out,source,colors,style,method,embed_legend,tree_display='representatives'):
    from Bio import Phylo
    index=source/'context_tree_index.tsv'
    if not index.exists():return # older projects lack metric-aware membership
    names=dict(db.select('genome','id name'))
    for row in read_tsv(index):
        p=source/row['tree']; tr=Phylo.read(p,'newick'); members=defaultdict(list)
        for r in read_tsv(p.with_name(p.stem+'_members.tsv')):members[r['representative']].append(r['region'])
        leaves=[]; pending=[tr.root]
        while pending:
            node=pending.pop()
            if node.clades: pending.extend(reversed(node.clades))
            else: leaves.append(node)
        rows=[]; pos={}; spans={}; yy=46
        # Always align to genuine tree leaf IDs, not arbitrary display order or structure collapse.
        expanded=(tree_display=='all' and sum(map(len,members.values()))<=5000)
        for leaf in leaves:
            ids=members[leaf.name] if expanded else [leaf.name]; first=yy
            for rid in ids:
                r=db.get('region',rid); fs=[annotate_feature(db,f) for f in db.region_features(rid)]; rows.append((r,fs,yy,len(members[leaf.name]) if not expanded else 1)); yy+=style['ROW_HEIGHT']
            pos[leaf]=(first+yy-style['ROW_HEIGHT'])/2; spans[leaf]=(first,yy-style['ROW_HEIGHT'])
        bounds=[0,1]+[v for _,fs,_,_ in rows for f in fs for v in (f['start'],f['end'])]; lo,hi=min(bounds),max(bounds); x=lambda p:480+style['CONTEXT_WIDTH']*(p-lo)/(hi-lo)
        depths={tr.root:0}; nodes=[]; stack=[tr.root]
        while stack:
            n=stack.pop(); nodes.append(n)
            for ch in reversed(n.clades):depths[ch]=depths[n]+max(0,ch.branch_length or 0);stack.append(ch)
        maxd=max(depths.values()); xp={n:12+195*depths[n]/maxd if maxd else 12 for n in nodes}
        for n in reversed(nodes):
            if n.clades:pos[n]=(min(pos[c] for c in n.clades)+max(pos[c] for c in n.clades))/2
        w=510+style['CONTEXT_WIDTH']; h=yy+20; legend=''
        if embed_legend:
            extra,legend=layout(entries((f for _,fs,_,_ in rows for f in fs),colors,style),w,style,h);h+=extra
        parts=[svg_open(w,h,style),f'<text x="10" y="20">Context similarity dendrogram ({escape(method)}; {escape(row["target"])}; {"all member regions" if expanded else "GCT representatives"}; not host phylogeny)</text>']
        for n in nodes:
            if n.clades:
                parts.append(f'<path d="M{xp[n]} {min(pos[c] for c in n.clades)} V{max(pos[c] for c in n.clades)}" stroke="#555" fill="none"/>')
                for ch in n.clades:parts.append(f'<path d="M{xp[n]} {pos[ch]} H{xp[ch]}" stroke="#555" fill="none"/>')
            else:
                parts.append(f'<path d="M{xp[n]} {pos[n]} H220" stroke="#888" stroke-dasharray="2 2"/>')
                first,last=spans[n]
                if first!=last: parts.append(f'<path d="M224 {first} H220 V{last} H224" stroke="#888" fill="none"/>')
        for r,fs,y,count in rows:
            label=names[r['genome']]+' / '+r['id']+(f' ×{count}' if count>1 else '')
            parts.append(f'<text x="230" y="{y+4}">{escape(label[:35])}<title>{escape(label)}</title></text>')
            parts.append(f'<line x1="480" x2="{480+style["CONTEXT_WIDTH"]}" y1="{y}" y2="{y}" stroke="{style["CONNECT_LINE_COLOR"]}"/>')
            parts.extend(arrow_svg(f,x,y,colors,style) for f in fs)
        (out/f'Gcluster_similarity_{p.stem[13:]}.svg').write_text(''.join(parts)+legend+'</g></svg>')
