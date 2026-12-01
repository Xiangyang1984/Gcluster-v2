"""Pure presentation configuration; never changes family assignments or statistics."""
import colorsys
import re
from collections import defaultdict, Counter
from functools import lru_cache
from pathlib import Path
from gcluster.core.common import ROOT, read_tsv, tsv, dump
from gcluster.homology.flank_rank import rank_order, write_rank

DEFAULT_CONFIG = ROOT / 'config' / 'figures' / 'figure_colors.conf'
DEFAULT_PALETTE = ROOT / 'config' / 'figures' / 'colors_configure_file'
DEFAULT_OVERRIDES = ROOT / 'config' / 'figures' / 'family_colors.tsv'
BASIC = {'black':'#000000','white':'#ffffff','red':'#ff0000','blue':'#0000ff',
         'gray':'#808080','grey':'#808080','dgray':'#404040'}


def rgb(value, palette):
    value = value.strip()
    if re.fullmatch(r'#[0-9a-fA-F]{6}', value):
        return value.lower()
    if re.fullmatch(r'\d+\s*,\s*\d+\s*,\s*\d+', value):
        parts = [int(x) for x in value.split(',')]
        if all(0 <= x <= 255 for x in parts):
            return '#%02x%02x%02x' % tuple(parts)
    if value.lower() in BASIC:
        return BASIC[value.lower()]
    if value.casefold() in palette:
        return palette[value.casefold()]
    raise ValueError('Invalid color: ' + value)


def settings(path):
    result = {}
    for n, line in enumerate(Path(path).read_text(encoding='utf-8-sig').splitlines(), 1):
        if not line.strip() or line.lstrip().startswith('#'):
            continue
        if '=' not in line:
            raise ValueError(f'{path}:{n}: expected key=value')
        key, val = (v.strip() for v in line.split('=', 1))
        if key in result:
            raise ValueError(f'{path}:{n}: duplicate setting {key}')
        result[key] = val
    return result


def read_palette(path):
    names, ordered = {}, []
    for line in Path(path).read_text(encoding='utf-8-sig').splitlines():
        if not line.strip() or line.lstrip().startswith('#'):
            continue
        name, value = (v.strip() for v in line.split('=', 1))
        c = rgb(value, {})
        # v1 contains repeated names: first definition wins; all unique RGBs retained.
        names.setdefault(name.casefold(), c)
        ordered.append(c)
    if not ordered:
        raise ValueError('Empty palette: ' + str(path))
    return names, list(dict.fromkeys(ordered))


def auto_color(i):
    if i >= 512:
        if i >= 512 + 16777216: raise ValueError('RGB palette exhausted')
        return '#%06x' % (((i-512)*104729+0x3579ac) % 16777216)
    r, g, b = colorsys.hsv_to_rgb((i * .61803398875) % 1, .50+(i%3)*.10, .78+(i%2)*.12)
    return '#%02x%02x%02x' % tuple(round(v * 255) for v in (r,g,b))


def resolve_style(a):
    names, palette = read_palette(getattr(a, 'palette', None) or DEFAULT_PALETTE)
    values = settings(DEFAULT_CONFIG)
    if getattr(a, 'color_config', None):
        custom = settings(a.color_config)
        unknown = custom.keys() - values.keys()
        if unknown:
            raise ValueError('Unknown figure setting: ' + ', '.join(sorted(unknown)))
        values.update(custom)
    for field, key in [('color_mode','COLOR_MODE'), ('min_family_color_frequency','MIN_FAMILY_COLOR_FREQUENCY'), ('color_frequency_unit','FREQUENCY_UNIT')]:
        value = getattr(a, field, None)
        if value is not None:
            values[key] = value
    for field, key in COLOR_OPTIONS.items():
        value = getattr(a, field, None)
        if value is not None: values[key] = value
    if values['LEGEND_LABEL'] not in ('family','counts','gene','product'):
        raise ValueError('Invalid LEGEND_LABEL')
    if values['COLOR_SELECTION'] not in ('all','threshold','top','auto','custom','none'):
        raise ValueError('Invalid COLOR_SELECTION')
    if values['COLOR_STRATEGY'] not in ('frequency','adjacency'):
        raise ValueError('Invalid COLOR_STRATEGY')
    if values['GENOME_FREQUENCY_DENOMINATOR'] not in ('represented','all'):
        raise ValueError('Invalid GENOME_FREQUENCY_DENOMINATOR')
    for key in ('MIN_COLOR_GENE_COUNT','MIN_COLOR_REGION_COUNT','MIN_COLOR_GENOME_COUNT','MAX_COLORED_FAMILIES'):
        values[key] = int(values[key])
        if values[key] < 0: raise ValueError(key+' must be nonnegative')
    for key in ('MIN_COLOR_REGION_PERCENT','MIN_COLOR_GENOME_PERCENT'):
        values[key] = float(values[key])
        if not 0 <= values[key] <= 100: raise ValueError(key+' must be 0..100')
    if values['COLOR_MODE'] not in ('palette','auto','custom','none','distinct','colorblind'):
        raise ValueError('Invalid COLOR_MODE')
    if values['FREQUENCY_UNIT'] not in ('region','genome','all-genomes'):
        raise ValueError('Invalid FREQUENCY_UNIT')
    freq = float(values['MIN_FAMILY_COLOR_FREQUENCY'])
    if not 0 <= freq <= 100:
        raise ValueError('MIN_FAMILY_COLOR_FREQUENCY must be 0..100')
    values['MIN_FAMILY_COLOR_FREQUENCY'] = freq
    for key in ('AUTO_EXTEND_PALETTE','SHOW_GENE_LABELS','COLOR_SINGLETONS','LEGEND_FUNCTION'):
        if isinstance(values[key],bool):
            continue
        if values[key] not in ('T','F'):
            raise ValueError(key + ' must be T or F')
        values[key] = values[key] == 'T'
    for key in ('GENE_LABEL_SIZE','GENOME_LABEL_SIZE','ROW_HEIGHT','ARROW_HEIGHT','ARROW_TIP','CONTEXT_WIDTH','GENOME_LABEL_WIDTH'):
        values[key] = int(values[key])
        if not 1 <= values[key] <= 10000:
            raise ValueError(key + ' must be 1..10000')
    for key in ('MARGIN_LEFT','MARGIN_RIGHT','MARGIN_TOP','MARGIN_BOTTOM','GENE_LABEL_OFFSET'):
        values[key]=int(values[key])
        if not 0 <= values[key] <= 10000: raise ValueError(key+' must be 0..10000')
    for key in ('GENE_LABEL_ROTATION','GENOME_LABEL_OFFSET'):
        values[key]=int(values[key])
        if not -360 <= values[key] <= 360: raise ValueError(key+' must be -360..360')
    for key in ('CDS_BORDER_WIDTH','GOI_BORDER_WIDTH'):
        values[key]=float(values[key])
        if not 0 <= values[key] <= 20: raise ValueError(key+' must be 0..20')
    if values['FONT_STYLE'] not in ('normal','bold','italic'): raise ValueError('Invalid FONT_STYLE')
    if values['ROW_HEIGHT'] < values['ARROW_HEIGHT'] + 10:
        raise ValueError('ROW_HEIGHT must exceed ARROW_HEIGHT by at least 10')
    if values['GENE_LABEL_MODE'] not in ('locus','family','product','gene'):
        raise ValueError('Invalid GENE_LABEL_MODE')
    for key in values:
        if key.endswith('_COLOR'):
            values[key] = rgb(values[key], names)
    custom = {}
    path = getattr(a,'family_colors',None) or DEFAULT_OVERRIDES
    for r in read_tsv(path):
        family = r['family'].strip()
        if not family or family in custom:
            raise ValueError('Empty or duplicate family override: ' + family)
        custom[family] = rgb(r['color'], names)
    return values, palette, custom


COLOR_OPTIONS = {
 'color_selection':'COLOR_SELECTION', 'color_strategy':'COLOR_STRATEGY',
 'min_color_gene_count':'MIN_COLOR_GENE_COUNT', 'min_color_region_count':'MIN_COLOR_REGION_COUNT',
 'min_color_genome_count':'MIN_COLOR_GENOME_COUNT', 'min_color_region_percent':'MIN_COLOR_REGION_PERCENT',
 'min_color_genome_percent':'MIN_COLOR_GENOME_PERCENT', 'max_colored_families':'MAX_COLORED_FAMILIES',
 'genome_frequency_denominator':'GENOME_FREQUENCY_DENOMINATOR', 'highlight_genes':'HIGHLIGHT_GENES',
 'highlight_families':'HIGHLIGHT_FAMILIES', 'legend_label':'LEGEND_LABEL', 'legend_function':'LEGEND_FUNCTION', 'color_singletons':'COLOR_SINGLETONS',
}

# Okabe-Ito qualitative palette; no claim of unlimited distinguishable colors.
CVD_PALETTE=['#0072b2','#e69f00','#009e73','#cc79a7','#56b4e9','#d55e00','#f0e442','#000000']

@lru_cache(maxsize=8192)
def lab(c):
    v=[int(c[i:i+2],16)/255 for i in (1,3,5)]
    r,g,b=[x/12.92 if x<=.04045 else ((x+.055)/1.055)**2.4 for x in v]
    xyz=[(.4124564*r+.3575761*g+.1804375*b)/.95047,
         .2126729*r+.7151522*g+.072175*b,
         (.0193339*r+.119192*g+.9503041*b)/1.08883]
    x,y,z=[t**(1/3) if t>.008856 else 7.787*t+16/116 for t in xyz]
    return (116*y-16,500*(x-y),200*(y-z))

def delta(c,d):
    return sum((x-y)**2 for x,y in zip(lab(c),lab(d)))**.5

class FamilyColors(dict):
    """Mapping remains JSON-compatible; auxiliary statistics stay in Python."""
    def __init__(self):
        super().__init__(); self.records={}; self.regions={}; self.region_genomes={}


def auto_limits(n):
    for limit,freq,cap in [(20,0,40),(100,5,35),(500,5,30),(1000,10,30),(5000,10,25),(10000,10,25)]:
        if n<=limit: return freq,cap
    return 10,20


_GENERIC_FUNCTIONS = {
    'hypothetical protein', 'conserved hypothetical protein', 'uncharacterized protein',
    'putative protein', 'protein of unknown function', 'unknown protein', 'protein',
    'unnamed protein product', 'predicted protein', 'cds', 'na', 'n/a', 'none',
}


def _clean_function(value):
    value = re.sub(r"\s+", " ", str(value or "")).strip(" ;,|\t\r\n")
    if not value or value.casefold() in _GENERIC_FUNCTIONS:
        return ''
    return value


def family_function_summary(db, gene_ids):
    """Infer a concise flank-family function from product and ARG/VF annotations.

    Specific ARG/VF reference annotations take priority when present. Otherwise,
    the most frequent informative product is preferred, with gene names as fallback.
    Generic hypothetical labels are used only when no informative annotation exists.
    """
    products, names, fallback_products, functional = Counter(), Counter(), Counter(), Counter()
    gene_ids = sorted(set(gene_ids))
    for gene_id in gene_ids:
        row = db.get('gene', gene_id)
        if not row:
            continue
        raw_product = re.sub(r"\s+", " ", str(row['product'] or '')).strip()
        if raw_product:
            fallback_products[raw_product] += 1
        product = _clean_function(raw_product)
        if product:
            products[product] += 1
        gene_name = _clean_function(row['gene_name'])
        if gene_name:
            names[gene_name] += 1
        for hit in db.rows('functional', gene=gene_id):
            labels = hit['labels']
            labels = labels if isinstance(labels, list) else [labels]
            labels = [str(x).strip() for x in labels if str(x or '').strip()]
            if not labels:
                continue
            # AMRG_TOOL stores [gene, organism, category, annotation]; AMRFinderPlus
            # stores [symbol, class, subclass, sequence name, method].
            if len(labels) >= 5:
                candidate = labels[0] or labels[3] or labels[1]
            elif len(labels) >= 4:
                candidate = labels[3] or labels[0] or labels[2]
            else:
                candidate = labels[0]
            candidate = _clean_function(candidate)
            if candidate:
                functional[f"{hit['kind']}: {candidate}"] += 1
    def best(counter):
        if not counter:
            return '', 0
        return sorted(counter.items(), key=lambda x: (-x[1], x[0].casefold(), x[0]))[0]
    value, support = best(functional)
    source = 'functional_annotation' if value else 'product'
    if not value:
        value, support = best(products)
    if not value:
        value, support = best(names)
        source = 'gene_name'
    if not value:
        value, support = best(fallback_products)
        source = 'generic_product' if value else 'unannotated'
    if not value:
        value = 'function unannotated'
    return value, source, support, len(gene_ids)



def family_styles(db, a, out):
    """Color only extracted non-anchor features; never mutate analysis tables."""
    style,palette,custom=resolve_style(a)
    region_genomes=dict(db.select('region','id genome'))
    regions,genomes,genes=defaultdict(set),defaultdict(set),defaultdict(set)
    adjacency=defaultdict(Counter); windows=defaultdict(list); anchor_families=set()
    tokens=lambda v:{x.strip().casefold() for x in v.split(',') if x.strip()}
    wanted=tokens(style['HIGHLIGHT_GENES']); family_wanted=tokens(style['HIGHLIGHT_FAMILIES'])
    highlighted=set(); matched=set(); inspected=set()
    for region,gene,family,position in db.select('feature','region gene family position'):
        if style['COLOR_STRATEGY']=='adjacency': windows[region].append((position,'__GOI_ANCHOR__' if position==0 else family))
        if position==0: anchor_families.add(family); continue
        regions[family].add(region); genomes[family].add(region_genomes[region]); genes[family].add(gene)
        if family.casefold() in family_wanted: highlighted.add(family)
        if wanted and gene not in inspected:
            inspected.add(gene); row=db.get('gene',gene)
            names={gene.casefold()}
            if row: names.update(str(row[k]).casefold() for k in ('gene_name','locus') if row[k])
            for hit in db.rows('functional',gene=gene):
                labels=hit['labels']
                for v in (labels if isinstance(labels,list) else [labels]):
                    names.add(str(v).casefold())
                    suffix=re.search(r'__\(([^()]+)\)$',str(v))
                    if suffix: names.add(suffix.group(1).casefold())
            if names & wanted: highlighted.add(family); matched.update(names & wanted)
    if style['COLOR_STRATEGY']=='adjacency':
        for window in windows.values():
            for (_,f),(_,g) in zip(sorted(window),sorted(window)[1:]):
                if f!=g: adjacency[f][g]+=1; adjacency[g][f]+=1
    del windows
    represented=len(set(region_genomes.values())); valid=len(db.valid_genomes()); nr=len(region_genomes)
    ng=valid if style['GENOME_FREQUENCY_DENOMINATOR']=='all' or style['FREQUENCY_UNIT']=='all-genomes' else represented
    genome_unit=style['FREQUENCY_UNIT']!='region'; denominator=ng if genome_unit else nr
    occurrences=genomes if genome_unit else regions
    unknown=custom.keys()-regions.keys()-anchor_families
    if unknown: raise ValueError('Unknown extracted family in override file: '+', '.join(sorted(unknown)[:10]))
    ignored=sorted(custom.keys()-regions.keys()); custom={f:c for f,c in custom.items() if f in regions}
    unknown_highlight=family_wanted-{f.casefold() for f in regions}
    if unknown_highlight: raise ValueError('Unknown extracted highlight family: '+', '.join(sorted(unknown_highlight)))
    mode,selection=style['COLOR_MODE'],style['COLOR_SELECTION']
    if mode=='custom' or selection=='custom':
        if not custom and not highlighted and regions: raise ValueError('custom selection requires an extracted family override or highlight')
    cap=style['MAX_COLORED_FAMILIES']; auto_freq=0
    if selection=='auto':
        auto_freq,auto_cap=auto_limits(nr)
        if cap: cap=min(cap,auto_cap)
        else: cap=auto_cap
    elif selection=='all': cap=0
    elif selection=='top' and not cap: raise ValueError('top selection requires positive MAX_COLORED_FAMILIES')
    minfreq=max(style['MIN_FAMILY_COLOR_FREQUENCY'],auto_freq)
    excluded={v for k,v in style.items() if k.endswith('_COLOR')} | set(custom.values())
    used=set(excluded); colors=FamilyColors(); colors.regions=regions; colors.region_genomes=region_genomes
    ordered=list(c for c in palette if c not in excluded)
    if mode=='colorblind': ordered=[c for c in CVD_PALETTE if c not in excluded]
    if mode=='auto': ordered=[]
    # Maintain minimum distance to reserved colors and all assigned colors incrementally.
    distinct=mode=='distinct' or (style['COLOR_STRATEGY']=='adjacency' and mode in ('palette','colorblind'))
    if distinct and mode!='colorblind':
        # Avoid nearly white, black, and low-chroma fills on small arrows.
        ordered=[c for c in ordered if 30<=lab(c)[0]<=85 and (lab(c)[1]**2+lab(c)[2]**2)**.5>=25 and delta(c,style['BACKGROUND_COLOR'])>=30 and delta(c,style['GOI_FILL_COLOR'])>=25]
        ordered.sort()  # deterministic ties independent of palette file order
    distances={c:min((delta(c,d) for d in excluded),default=100) for c in ordered} if distinct else {}
    auto_index=color_rank=ordinary=0
    order=rank_order(genomes)
    ranks=write_rank(out,region_genomes,regions,genomes,genes,valid)
    # Allocate explicit highlight families before automatic families, in the same deterministic rank order.
    allocation=[f for f in order if f in highlighted]+[f for f in order if f not in highlighted] if highlighted else order
    for family in allocation:
        rp=100*len(regions[family])/nr if nr else 0; gp=100*len(genomes[family])/ng if ng else 0
        freq=gp if genome_unit else rp; rank=''; reason=''
        if mode=='none' or selection=='none': c,source=style['UNCOLORED_COLOR'],'disabled'
        elif family.startswith('UNASSIGNED_'): c,source=style['UNASSIGNED_COLOR'],'unassigned'
        elif family in custom: c,source=custom[family],'override'
        elif family not in highlighted and len(genes[family])==1 and not style['COLOR_SINGLETONS']: c,source=style['SINGLETON_COLOR'],'singleton'
        elif family not in highlighted and (mode=='custom' or selection=='custom'): c,source=style['UNCOLORED_COLOR'],'filtered'; reason='custom_only'
        elif family not in highlighted and (len(genes[family])<style['MIN_COLOR_GENE_COUNT'] or len(regions[family])<style['MIN_COLOR_REGION_COUNT'] or len(genomes[family])<style['MIN_COLOR_GENOME_COUNT'] or rp<style['MIN_COLOR_REGION_PERCENT'] or gp<style['MIN_COLOR_GENOME_PERCENT'] or freq<minfreq):
            c,source=style['UNCOLORED_COLOR'],'filtered'; reason='threshold'
        elif family not in highlighted and cap and ordinary>=cap: c,source=style['UNCOLORED_COLOR'],'filtered'; reason='cap'
        else:
            source='palette' if mode=='palette' else mode
            if ordered:
                if distinct:
                    neigh=[(style['GOI_FILL_COLOR'] if g=='__GOI_ANCHOR__' else colors.get(g,custom.get(g)),w) for g,w in adjacency[family].items()]
                    neigh=[(d,w) for d,w in neigh if d and d not in (style['UNCOLORED_COLOR'],style['SINGLETON_COLOR'])]
                    def score(c):
                        local=sum(delta(c,d)*w for d,w in neigh)/sum(w for _,w in neigh) if neigh else distances[c]
                        return .65*distances[c]+.35*local if style['COLOR_STRATEGY']=='adjacency' else distances[c]
                    c=max(ordered,key=score); ordered.remove(c)
                    for d in ordered: distances[d]=min(distances[d],delta(c,d))
                else: c=ordered.pop(0)
            elif not style['AUTO_EXTEND_PALETTE'] and mode!='auto' or mode=='colorblind':
                c,source=style['UNCOLORED_COLOR'],'palette_exhausted'; reason='palette_exhausted'
            else:
                while True:
                    c=auto_color(auto_index); auto_index+=1
                    if c not in used: break
                source='auto'
            if source!='palette_exhausted':
                used.add(c); color_rank+=1; rank=color_rank
                if family in highlighted: source='highlight'
                else: ordinary+=1
        colors[family]=c
        rep=min(genes[family]); gene_row=db.get('gene',rep)
        if style['LEGEND_FUNCTION']:
            family_function, function_source, function_support, function_members = family_function_summary(db, genes[family])
        else:
            family_function, function_source, function_support, function_members = '', 'not_requested', 0, len(genes[family])
        colors.records[family]={'family':family,'flank_rank':ranks.get(family,''),'color':c,'observed':len(occurrences[family]),'denominator':denominator,'frequency_percent':round(freq,6),'source':source,'flank_unique_genes':len(genes[family]),'automatic_color_rank':rank,'region_count':len(regions[family]),'genome_count':len(genomes[family]),'region_percent':round(rp,6),'genome_percent':round(gp,6),'filter_reason':reason,'representative_gene_id':rep,'representative_gene_name':gene_row['gene_name'] if gene_row else '', 'representative_product':gene_row['product'] if gene_row else '', 'family_function':family_function,'function_source':function_source,'function_support':function_support,'function_members':function_members}
    # Stable legend/table order is independent of page or tree ordering.
    colors.records={f:colors.records[f] for f in order}
    fields=['family','flank_rank','color','observed','denominator','frequency_percent','source','flank_unique_genes','automatic_color_rank','region_count','genome_count','region_percent','genome_percent','filter_reason','representative_gene_id','representative_gene_name','representative_product','family_function','function_source','function_support','function_members']
    tsv(out/'gene_family_colors.tsv',fields,([r[k] for k in fields] for r in colors.records.values()))
    tsv(out/'family_functions.tsv',['family','flank_rank','family_function','function_source','function_support','function_members','genome_count'],((r['family'],r['flank_rank'],r['family_function'],r['function_source'],r['function_support'],r['function_members'],r['genome_count']) for r in colors.records.values()))
    dump(out/'figure_style.json',style)
    dump(out/'family_color_scope.json',{'scope':'extracted_non_anchor_features','frequency_unit':style['FREQUENCY_UNIT'],'denominator':denominator,'extracted_regions':nr,'represented_genomes':represented,'valid_genomes':valid,'genome_denominator':ng,'family_count':len(regions),'automatic_colors_assigned':color_rank,'ordinary_colors_assigned':ordinary,'effective_max_colored_families':cap,'effective_min_family_color_frequency':minfreq,'selection':selection,'source_counts':dict(Counter(r['source'] for r in colors.records.values())),'ordering':'descending unique flank genome count, then ascending family ID; highlights first for allocation','singleton_rule':'one distinct non-anchor gene ID in extracted contexts','anchor_only_families':sorted(anchor_families-regions.keys()),'ignored_anchor_only_overrides':ignored,'unmatched_highlight_genes':sorted(wanted-matched),'highlighted_families':sorted(highlighted),'color_singletons':style['COLOR_SINGLETONS']})
    return colors,style


def feature_style(f, colors, style):
    """Anchor is a separate visual role, not a separate biological family."""
    if f['position'] == 0:
        return style['GOI_FILL_COLOR'], style['GOI_BORDER_COLOR'], style['GOI_LABEL_COLOR']
    kind = f.get('feature_type','CDS')
    border = style['RNA_BORDER_COLOR'] if kind == 'RNA' else style['PSEUDO_BORDER_COLOR'] if kind == 'pseudo' or f.get('partial') else style['CDS_BORDER_COLOR']
    return colors[f['family']], border, style['GENE_LABEL_COLOR']
