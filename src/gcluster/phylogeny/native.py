"""Native IQ-TREE2 configuration, independent of pubAutoTree profiles."""
import re
from gcluster.core.common import dump

CHOICES = {'native_tree_sequence': ('protein','nucleotide'),
           'native_tree_alignment': ('mafft','muscle','codon')}
FIELDS = (*CHOICES,'native_tree_model','native_tree_bootstrap')


def settings(a,cfg):
    if getattr(a,'tree',None)!='core':
        if any(getattr(a,k,None) is not None for k in FIELDS):
            raise ValueError('Native tree options require --tree iqtree2 (or core)')
        return None
    seq=getattr(a,'native_tree_sequence',None) or cfg.get('NATIVE_TREE_SEQUENCE','protein')
    aligner=getattr(a,'native_tree_alignment',None) or cfg.get('NATIVE_TREE_ALIGNMENT','mafft')
    model=getattr(a,'native_tree_model',None) or cfg.get('NATIVE_TREE_MODEL','MFP')
    boot=getattr(a,'native_tree_bootstrap',None)
    if boot is None: boot=int(cfg.get('NATIVE_TREE_BOOTSTRAP','0'))
    if seq not in CHOICES['native_tree_sequence'] or aligner not in CHOICES['native_tree_alignment']:
        raise ValueError('Invalid native tree sequence/alignment setting')
    if aligner=='codon' and seq!='nucleotide': raise ValueError('Native codon alignment requires nucleotide sequences')
    if model.lower()=='auto': model='MFP'
    if not re.fullmatch(r'[A-Za-z0-9_.+{},\-]+',model): raise ValueError('Invalid IQ-TREE2 model string')
    # Guard the common DNA/protein model mix-ups; IQ-TREE2 validates its full model vocabulary.
    base=model.split('+')[0].upper()
    if (seq=='protein' and base in {'GTR','HKY','HKY85','JC','JC69','K2P','K80','TN93','F81','SYM'}) or (seq=='nucleotide' and base in {'LG','LG4M','LG4X','WAG','JTT','JTTDCMUT','DAYHOFF','BLOSUM62','VT','MTREV','MTMAM','CPREV','GTR20'}):
        raise ValueError('IQ-TREE2 model incompatible with native alignment alphabet')
    if boot!=0 and boot<1000: raise ValueError('Native ultrafast bootstrap must be 0 (disabled) or at least 1000')
    return {'sequence':seq,'alignment':aligner,'model':model,'bootstrap':boot,'engine':'IQ-TREE2'}


def check(runner,a):
    s=settings(a,runner.cfg)
    keys=['MUSCLE' if s['alignment']=='muscle' else 'MAFFT','IQTREE2']
    for k in keys: runner.probe(k)
    return keys


def infer(alignment,out,runner,a,dest,s):
    import shutil
    aln=out/('core_alignment.faa' if s['sequence']=='protein' else 'core_alignment.fna')
    shutil.copyfile(alignment,aln)
    dump(out/'native_tree_settings.json',s)
    args=[runner.exe('iqtree2'),'-s',aln,'-st','AA' if s['sequence']=='protein' else 'DNA','-m',s['model'],'-nt',a.threads,'-pre',out/'core']
    if s['bootstrap']: args.extend(['-B',s['bootstrap']])
    runner.run(args,'core_iqtree')
    shutil.copyfile(out/'core.treefile',dest)
