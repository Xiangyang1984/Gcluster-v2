"""Shared SVG legends: use exactly the arrow fill/border styles, not a second palette."""
from html import escape
from gcluster.visualization.colors import feature_style


def family_label(family,record,style):
    mode=style.get('LEGEND_LABEL','counts')
    if not record: return family
    # Rank is a display annotation; the original HGF ID remains the clickable key.
    if record.get('flank_rank'): family=f"#{record['flank_rank']} {family}"
    show_function=bool(style.get('LEGEND_FUNCTION',False))
    function=(record.get('family_function') or '').strip() if show_function else ''
    if mode=='family': base=family
    elif mode in ('gene','product'):
        key='representative_gene_name' if mode=='gene' else 'representative_product'
        name=(function if mode=='product' and function else record.get(key,''))
        base=family+' / '+name[:42] if name else family
    else:
        base=f"{family} ({record['genome_count']} genomes; {record['genome_percent']:.1f}%)"
    if function and function.casefold() not in base.casefold():
        if len(function) > 72:
            shortened = function[:69].rsplit(' ', 1)[0] or function[:69]
            function = shortened.rstrip(' ,;:') + '…'
        base += ' — ' + function
    return base


def entries(features, colors, style, all_families=False):
    families=set(); anchor=False; rna=False; pseudo=False; kinds=set()
    for f in features:
        kinds.update(r['kind'] for r in f.get('functional',[]))
        if f['position']==0: anchor=True
        else: families.add(f['family'])
        rna |= f.get('feature_type')=='RNA'
        pseudo |= f.get('feature_type')=='pseudo' or bool(f.get('partial'))
    out=[]
    if anchor or all_families:
        out.append(('GOI anchor (visual role)',style['GOI_FILL_COLOR'],style['GOI_BORDER_COLOR']))
    records=getattr(colors,'records',{})
    grouped={}
    for family in records or colors:
        if family not in families and not all_families: continue
        c=colors[family]; record=records.get(family,{})
        source=record.get('source','palette')
        if source == 'unassigned':
            key=('Unassigned',c); grouped[key]=grouped.get(key,0)+1
        elif source in ('filtered','disabled','palette_exhausted','singleton') and not style.get('LEGEND_FUNCTION',False):
            category='Singleton' if source=='singleton' else 'Other families (not colored)'
            key=(category,c); grouped[key]=grouped.get(key,0)+1
        else:
            label=family_label(family,record,style)
            out.append((label,c,style['CDS_BORDER_COLOR']))
    for (category,c),n in sorted(grouped.items()):
        out.append((f'{category}: {n}',c,style['CDS_BORDER_COLOR']))
    if rna: out.append(('RNA border',style['BACKGROUND_COLOR'],style['RNA_BORDER_COLOR']))
    if pseudo: out.append(('Partial / pseudo border',style['BACKGROUND_COLOR'],style['PSEUDO_BORDER_COLOR']))
    for k in sorted(kinds): out.append((k+" reference match (dot)",style[k+'_MARKER_COLOR'],"#333333"))
    return out


def layout(items, width, style, top=0):
    """Return the height and SVG fragment. Keep all page entries, wrap to rows."""
    import math
    font=max(9,min(13,style['GENOME_LABEL_SIZE']))
    cell=max(160,int(max((len(x[0]) for x in items),default=20)*font*.65)+50)
    cols=max(1,int((width-20)//cell)); cell=(width-20)/cols
    step=font+10; height=44+step*math.ceil(len(items)/cols)
    p=[f'<g id="family-legend" font-size="{font}"><line x1="10" x2="{width-10}" y1="{top+5}" y2="{top+5}" stroke="{style["CONNECT_LINE_COLOR"]}"/><text x="10" y="{top+23}" font-weight="bold">Homologous protein families</text>']
    for i,(name,color,border) in enumerate(items):
        x=10+(i%cols)*cell; y=top+32+(i//cols)*step
        symbol=(f'<circle cx="{x+11}" cy="{y+font/2}" r="3" fill="{color}"/>' if name.endswith('(dot)') else f'<rect x="{x}" y="{y}" width="22" height="{font}" fill="{color}" stroke="{border}" stroke-width="1.2"/>')
        p.append(f'<g class="legend-entry" data-family="{escape(name,quote=True)}">{symbol}<text x="{x+29}" y="{y+font-1}">{escape(name)}</text></g>')
    if not items: p.append(f'<text x="10" y="{top+40}">No displayed families</text>')
    return height,''.join(p)+'</g>'


def compact_legend(colors,style):
    """HTML legend items: clickable family ID only for explicitly colored families."""
    result=[{'label':'GOI anchor (visual role)','color':style['GOI_FILL_COLOR']}]
    grouped={}
    for f,r in colors.records.items():
        source=r['source']; c=r['color']
        if source == 'unassigned':
            key=('Unassigned',c); grouped[key]=grouped.get(key,0)+1
        elif source in ('filtered','disabled','palette_exhausted','singleton') and not style.get('LEGEND_FUNCTION',False):
            category='Singleton' if source=='singleton' else 'Other families (not colored)'
            key=(category,c); grouped[key]=grouped.get(key,0)+1
        else: result.append({'label':family_label(f,r,style),'color':c,'family':f})
    result.extend({'label':f'{name}: {n}','color':c} for (name,c),n in sorted(grouped.items()))
    return result
