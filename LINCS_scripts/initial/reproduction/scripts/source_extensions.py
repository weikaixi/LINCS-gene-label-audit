"""Replay the remaining 17 CSV files from local, fingerprinted source material.

This driver uses no network access and imports no upstream notebooks.
"""
from pathlib import Path
import argparse,sys,json,io,contextlib
P=Path(__file__).resolve().parent
BASE=P.parent
sys.path.insert(0,str(P))
from source_all import digest,compare,need

def rebuild(checked,read_at,out,tables=BASE/'outputs',expected=None):
    import block_extension,plates,panel_reference,single_deletion,term_replay
    if expected is None:expected={q:BASE.parent/'supplement'/q for q in (
        'Block_sensitivity','Plate_sensitivity','Calibration','Deletion','Term_sensitivity')}
    need(not out.exists(),'A new output directory is required')
    out.mkdir(parents=True)
    rep={'script_sha256':digest(Path(__file__)),'matches':{},'stdout':{}}
    for q,name in [(block_extension,'Block_sensitivity'),(plates,'Plate_sensitivity'),
                   (panel_reference,'Calibration'),(single_deletion,'Deletion'),(term_replay,'Term_sensitivity')]:
        buf=io.StringIO()
        with contextlib.redirect_stdout(buf):
            if q==term_replay:q.main(checked,out/name,tables)
            else:q.main(checked,read_at,out/name)
        t=compare(out/name,expected[name])
        for fn,v in t.items():rep['matches'][name+'/'+fn]=v
        rep['stdout'][name]=buf.getvalue().strip()
        print('Rebuilt',name,len(t),'tables',flush=True)
    rep['all_outputs_equal']=len(rep['matches'])==17 and all(rep['matches'].values())
    with (out/'comparison.json').open('x',encoding='utf-8')as fp:json.dump(rep,fp,indent=2)
    need(rep['all_outputs_equal'],'At least one CSV differs. Inspect comparison.json and the software versions.')
    print('All 17 additional CSV files match byte for byte.')
if __name__=='__main__':
    a=argparse.ArgumentParser(description=__doc__)
    a.add_argument('--input',required=True,type=Path);a.add_argument('--out',required=True,type=Path)
    p=a.parse_args()
    from verify_sources import fetcher
    src=p.input.resolve()
    out=p.out.resolve()
    need(not out.exists() and out!=src and not out.is_relative_to(src) and not out.is_relative_to(BASE.parent),
         'Choose a new directory outside the package and inputs')
    rebuild(*fetcher(src),out)
