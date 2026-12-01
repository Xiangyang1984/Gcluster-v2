from gcluster.core.common import tsv, fa_write, os, shutil, Path, defaultdict
from Bio import Phylo, SeqIO
import io
from gcluster.phylogeny.pubautotree import is_core, effective_settings
class TreeUnavailable(RuntimeError):
    """Expected biological absence of a usable requested tree, not a tool error."""


def phylogeny(db,out,runner,a,plan=None,context_dir=None,prepared_dir=None):
    out.mkdir(exist_ok=True); dest=out/'genome_tree.nwk'; gids=db.valid_genomes(); names=defaultdict(list)
    for g,n in db.select('genome','id name'): names[n].append(g)
    if a.tree_file: shutil.copyfile(a.tree_file,dest)
    elif a.tree=='none': return []
    elif len(gids)<2: raise TreeUnavailable('At least two valid genomes needed for tree')
    elif is_core(a):
        from gcluster.homology.shared_families import tree_mapping
        from gcluster.phylogeny.core_selection import build_alignment
        if plan is None: raise ValueError('Missing core tree family plan')
        mapping=tree_mapping(db,out,runner,plan,context_dir,prepared_dir)
        if a.tree=='pubautotree':
            _,profile,_=effective_settings(runner.cfg,a)
            alphabet='nucleotide' if profile[15].startswith('nucleotide') else 'protein'
            aligner=getattr(a,'tree_alignment',None) or 'muscle'
        else:
            from gcluster.phylogeny.native import settings
            native=settings(a,runner.cfg); alphabet=native['sequence']; aligner=native['alignment']
        alignment=build_alignment(db,mapping,gids,out/'core_selection',runner,a,alphabet,aligner)
        if a.tree=='core':
            from gcluster.phylogeny.native import infer
            shutil.copyfile(out/'core_selection/core_families.tsv',out/'core_families.tsv')
            infer(alignment,out,runner,a,dest,native)
        else:
            from gcluster.phylogeny.pubautotree import infer
            infer(db,out,runner,a,gids,dest,precomputed=alignment.parent)
    elif a.tree in ('pubautotree','marker','ani'):
        from gcluster.phylogeny.pubautotree import infer
        infer(db,out,runner,a,gids,dest)
    tr=Phylo.read(dest,'newick'); seen=set(); order=[]
    for leaf in tr.get_terminals():
        name=leaf.name; g=name if name in gids else names[name][0] if len(names[name])==1 and names[name][0] in gids else None
        if not g or g in seen: raise ValueError('Unmapped or duplicate tree leaf: '+str(name))
        seen.add(g); leaf.name=g; order.append(g)
    if seen!=set(gids): raise ValueError('Tree leaf set differs from valid genomes: '+str(sorted(set(gids)-seen)[:10]))
    Phylo.write(tr,dest,'newick'); tsv(out/'tree_mapping.tsv',['genome','name'],((g,db.get('genome',g)['name']) for g in order)); return order
