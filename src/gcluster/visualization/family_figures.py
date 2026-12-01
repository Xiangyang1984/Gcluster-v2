"""Bounded overview graphics, independent of the chosen family color threshold."""
from collections import Counter
from html import escape
from gcluster.core.common import tsv
from gcluster.visualization.drawing import svg_open


def family_figures(db,out,colors,style):
    records=colors.records
    # All non-anchor families, including uncolored and singleton families, are counted.
    # Unassigned features are not homolog families and are excluded from these two summaries.
    families=[f for f in records if not f.startswith('UNASSIGNED_')]
    bins=[0]*10
    for f in families:
        bins[min(9,int(records[f]['genome_percent']//10))]+=1
    tsv(out/'family_frequency_distribution.tsv',['lower_percent','upper_percent','families','upper_inclusive'],((10*i,10*(i+1),v,'yes' if i==9 else 'no') for i,v in enumerate(bins)))
    parts=[svg_open(850,300,style),'<text x="12" y="22" font-weight="bold">Flank family genome prevalence (all observed flank families)</text>',f'<text x="12" y="43" font-size="11">Denominator: {(len(db.valid_genomes()) if style["GENOME_FREQUENCY_DENOMINATOR"]=="all" or style["FREQUENCY_UNIT"]=="all-genomes" else len(set(colors.region_genomes.values())))} genomes; includes partial contexts; families: {len(families)}</text>']
    mx=max(bins+[1]); mx=max(mx,1)
    for i,v in enumerate(bins):
        x=65+i*76; h=175*v/mx
        parts.append(f'<rect x="{x}" y="{235-h}" width="55" height="{h}" fill="#4477aa"/><text x="{x+27}" y="{230-h}" text-anchor="middle" font-size="11">{v}</text><text x="{x+27}" y="253" text-anchor="middle" font-size="10">{i*10}–{(i+1)*10}</text>')
    parts.append('<text x="425" y="279" text-anchor="middle">Genome prevalence (%)</text></g></svg>')
    (out/'family_frequency_distribution.svg').write_text(''.join(parts),encoding='utf-8')
    # GCT rows summarize all member contexts (not just plotted representatives).
    rtypes={r['id']:(r['target'],r['gct'] or 'unclassified') for r in db.rows('region')}
    counts=Counter(rtypes.values())
    top_types=sorted(counts,key=lambda x:(-counts[x],x))[:50]
    top_families=families[:40]
    selected=set(top_types); by_family={f:Counter(rtypes[r] for r in colors.regions[f] if rtypes[r] in selected) for f in top_families}
    tsv(out/'family_GCT_heatmap.tsv',['target','gct','regions','family','regions_with_family','fraction'],((t,g,counts[t,g],f,by_family[f][t,g],round(by_family[f][t,g]/counts[t,g],8)) for t,g in top_types for f in top_families))
    w=310+max(1,len(top_families))*22+30; h=165+max(1,len(top_types))*20+42
    p=[svg_open(w,h,style),'<text x="10" y="20" font-weight="bold">Family prevalence by context type (GCT)</text>',f'<text x="10" y="39" font-size="11">Top {len(top_types)}/{len(counts)} GCTs and {len(top_families)}/{len(families)} families by genome count; includes partial contexts; not a full matrix</text>']
    if not top_types or not top_families: p.append('<text x="10" y="80">No assigned flank families or regions</text>')
    for j,f in enumerate(top_families):
        x=320+j*22; p.append(f'<text x="{x}" y="151" transform="rotate(-60 {x} 151)" font-size="9">{escape(f)}</text>')
    for i,(t,g) in enumerate(top_types):
        y=158+i*20; name=f'{t} / {g} (n={counts[t,g]})'; p.append(f'<text x="8" y="{y+14}" font-size="10">{escape(name[:49])}<title>{escape(name)}</title></text>')
        for j,f in enumerate(top_families):
            n=by_family[f][t,g]; v=n/counts[t,g]; c='#%02x%02x%02x'%tuple(round(a+(b-a)*v) for a,b in zip((249,249,249),(39,96,152)))
            p.append(f'<rect x="{310+j*22}" y="{y}" width="21" height="19" fill="{c}" stroke="#dddddd" stroke-width="0.4"><title>{escape(f)}: {n}/{counts[t,g]} ({v:.1%})</title></rect>')
    y=h-30
    for j in range(11):
        v=j/10; c='#%02x%02x%02x'%tuple(round(a+(b-a)*v) for a,b in zip((249,249,249),(39,96,152)))
        p.append(f'<rect x="{10+j*18}" y="{y}" width="18" height="10" fill="{c}"/>')
    p.append(f'<text x="10" y="{y+24}" font-size="10">0%</text><text x="188" y="{y+24}" font-size="10">100%</text><text x="230" y="{y+10}" font-size="11">Fraction of regions with family</text></g></svg>')
    (out/'family_GCT_heatmap.svg').write_text(''.join(p),encoding='utf-8')
    # A separate binary heatmap of complete contexts only; zeros in incomplete
    # windows must not be presented as confirmed absences.
    complete=sorted(r['id'] for r in db.rows('region') if not r['left_missing'] and not r['right_missing'])
    chosen_regions=complete if len(complete)<=100 else [complete[i*(len(complete)-1)//99] for i in range(100)]
    tsv(out/'family_presence_heatmap.tsv',['region','family','present'],((r,f,int(r in colors.regions[f])) for r in chosen_regions for f in top_families))
    w=250+max(1,len(top_families))*22+30; h=165+max(1,len(chosen_regions))*16+45
    p=[svg_open(w,h,style),'<text x="10" y="20" font-weight="bold">Flank family presence / absence (complete regions)</text>',f'<text x="10" y="40" font-size="11">{len(chosen_regions)}/{len(complete)} complete regions, evenly spaced by ID if &gt;100; top {len(top_families)} families</text>']
    if not chosen_regions or not top_families: p.append('<text x="10" y="80">No complete regions or assigned flank families</text>')
    for j,f in enumerate(top_families):
        x=260+j*22; p.append(f'<text x="{x}" y="151" transform="rotate(-60 {x} 151)" font-size="9">{escape(f)}</text>')
    for i,r in enumerate(chosen_regions):
        y=158+i*16; p.append(f'<text x="8" y="{y+12}" font-size="10">{escape(r)}</text>')
        for j,f in enumerate(top_families):
            v=int(r in colors.regions[f]); c='#276098' if v else '#f9f9f9'
            p.append(f'<rect x="{250+j*22}" y="{y}" width="21" height="15" fill="{c}" stroke="#dddddd" stroke-width="0.4"><title>{escape(r)} / {escape(f)}: {v}</title></rect>')
    y=h-28; p.append(f'<rect x="10" y="{y}" width="18" height="12" fill="#276098"/><text x="34" y="{y+10}" font-size="11">Present</text><rect x="110" y="{y}" width="18" height="12" fill="#f9f9f9" stroke="#999"/><text x="134" y="{y+10}" font-size="11">Absent in extracted region</text></g></svg>')
    (out/'family_presence_heatmap.svg').write_text(''.join(p),encoding='utf-8')
