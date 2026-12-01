"""One project-wide rank for extracted non-anchor families, independent of engine/scope.
HGF identifiers and memberships are never changed by this presentation rank.
"""
from collections import defaultdict
from gcluster.core.common import tsv


def rank_order(genomes):
    return sorted(genomes, key=lambda f: (f.startswith('UNASSIGNED_'), -len(genomes[f]), f))


def collect(db):
    region_genomes = dict(db.select('region', 'id genome'))
    regions, genomes, genes = defaultdict(set), defaultdict(set), defaultdict(set)
    for region, gene, family, pos in db.select('feature', 'region gene family position'):
        if pos == 0:
            continue
        regions[family].add(region)
        genomes[family].add(region_genomes[region])
        genes[family].add(gene)
    return region_genomes, regions, genomes, genes


def write_rank(out, region_genomes, regions, genomes, genes, valid_count):
    """Include every assigned flank family, including singleton and uncolored ones."""
    order = [f for f in rank_order(genomes) if not f.startswith('UNASSIGNED_')]
    represented = len(set(region_genomes.values()))
    tsv(out/'flank_family_genome_prevalence.tsv',
        ['flank_rank','family','genome_count','unique_gene_count','region_count',
         'represented_genomes','valid_genomes','genome_percent','all_valid_genome_percent'],
        ((i,f,len(genomes[f]),len(genes[f]),len(regions[f]),represented,valid_count,
          round(100*len(genomes[f])/represented,6) if represented else 0,
          round(100*len(genomes[f])/valid_count,6) if valid_count else 0)
         for i,f in enumerate(order,1)))
    ranks = {f:i for i,f in enumerate(order,1)}
    tsv(out/'flank_family_members.tsv',['flank_rank','family','gene'],
        ((ranks[f],f,g) for f in order for g in sorted(genes[f])))
    return ranks


def export_regional(db, out):
    """Sort the existing regional membership exports without changing their IDs/schema."""
    rg, regions, genomes, genes = collect(db)
    ranks = write_rank(out, rg, regions, genomes, genes, len(db.valid_genomes()))
    members = defaultdict(set)
    for gene,family in db.select('feature','gene family',distinct=True):
        members[family].add(gene)
    # Anchor-only families are retained for compatibility, after ranked flank families.
    order = sorted(members, key=lambda f: (f.startswith('UNASSIGNED_'), ranks.get(f, len(ranks)+1), f))
    tsv(out/'region_gene_families.tsv',['gene','family'],((g,f) for f in order for g in sorted(members[f])))
    with (out/'all_orthomcl.out').open('w') as fh:
        for f in order:
            gs=sorted(members[f]); fh.write(f'{f}({len(gs)} genes): '+ ' '.join(gs)+'\n')
    return ranks
