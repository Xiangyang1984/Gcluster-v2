"""CLI command dispatcher."""
import sys
from gcluster.cli.arguments import parser
from gcluster.core.common import Runner,config
from gcluster.core.pipeline import run
from gcluster.core.project import plot,resim,recluster,export
def main(argv=None):
    argv=list(sys.argv[1:] if argv is None else argv)
    if not argv: argv=['--help']
    if '--plot-only' in argv: argv=['plot']+[x for x in argv if x!='--plot-only']
    elif not argv or argv[0] not in ('run','plot','similarity','recluster','export','check','serve','--version'):
        if argv and argv[0] not in ('-h','--help'): argv=['run']+argv
    a=parser().parse_args(argv)
    try:
        if a.command=='run': run(a)
        elif a.command=='plot': plot(a)
        elif a.command=='similarity': resim(a)
        elif a.command=='recluster': recluster(a)
        elif a.command=='export': export(a)
        elif a.command=='serve':
            from gcluster.service.webserver import serve
            serve(a)
        elif a.command=='check':
            import tempfile
            errors=0
            with tempfile.TemporaryDirectory() as tmp:
                r=Runner(tmp,config(a.config));
                if a.tree:
                    from gcluster.phylogeny.pubautotree import check,normalize_tree,is_core,has_core,tree_runs,mode_for
                    normalize_tree(a)
                    from gcluster.homology.registry import check_engine
                    from gcluster.phylogeny.native import settings as native_settings
                    native_settings(a,r.cfg)
                    if a.tree=='similarity':
                        if a.tree_cluster_tool!='auto': raise ValueError('Context similarity does not require a tree family engine')
                        import scipy
                        import rapidfuzz
                        print('Context similarity: SciPy and RapidFuzz available; no external host tree engine required'); return 0
                    if has_core(a):
                        tool=a.tree_cluster_tool
                        if tool=='auto': tool='mmseqs2'  # default Gcluster engine; specify actual tool to check others
                        check_engine(r,tool,a.orthomcl_search,probe=True)
                        if a.tree=='core':
                            from gcluster.phylogeny.native import check as native_check
                            print('Core tree: '+tool+', '+', '.join(native_check(r,a))); return 0
                        print('Core family engine: '+tool)
                    elif a.tree_cluster_tool!='auto': raise ValueError('Tree family engine requires core or pubautotree')
                    for _,b in tree_runs(a):
                        print('pubAutoTree '+str(b.pubautotree_method)+': '+', '.join(check(r,b,precomputed=is_core(b))))
                    return 0
                if a.functional:
                    from gcluster.annotation.amrg_tool import check as check_amrg_tool
                    from gcluster.annotation.amrfinder import check as check_amrfinder
                    try:
                        # VF is always checked against the bundled AMRG_TOOL/VFDB branch.
                        check_amrg_tool(r, arg=(a.arg_tool == 'amrg'), vf=True)
                        print('AMRG_TOOL: available (ARG backend selected: '+a.arg_tool+'; VF backend: AMRG_TOOL)')
                    except Exception as exc:
                        print('AMRG_TOOL: unavailable —', exc); errors += 1
                    if a.arg_tool == 'amrfinder':
                        try:
                            check_amrfinder(r)
                            print('AMRFinderPlus: available (ARG alternative)')
                        except Exception as exc:
                            print('AMRFinderPlus: unavailable —', exc); errors += 1
                    return bool(errors)
                if a.homology:
                    from gcluster.homology.registry import ENGINES, check_engine
                    for k,e in ENGINES.items():
                        if k in ('import','exact'): continue
                        try: check_engine(r,k,a.orthomcl_search,probe=True); print(k,': available ('+','.join(e.scopes)+')')
                        except Exception as exc: print(k,': unavailable —',exc); errors+=1
                    return bool(errors)
                for k in a.tools:
                    try: print(k,':',' '.join(r.probe(k)))
                    except Exception as e: print(k,':',e); errors+=1
            return bool(errors)
    except Exception as e:
        print('ERROR:',e,file=sys.stderr); return 1
    return 0
if __name__=='__main__': sys.exit(main())
