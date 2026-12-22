"""Replay the source-dependent work into new directories, with hash and content checks.
This optional driver reads local inputs only. Never executes upstream notebooks.
"""
from pathlib import Path
import argparse,sys,json,hashlib,io,contextlib
P=Path(__file__).resolve().parent
BASE=P.parent
def digest(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def need(c,v):
    if not c:raise ValueError(v)
def merge(p,q,parts):
    q.mkdir(exist_ok=False)
    for sub in parts:
        for f in (p/sub).iterdir():
            need(f.is_file() and f.suffix in ('.csv','.json'),'Extra files in source replay')
            dest=q/f.name
            with dest.open('xb') as fp:fp.write(f.read_bytes())
            need(digest(dest)==digest(f),'Readback failure')
def compare(q,ref):
    files={f.name:f for f in q.glob('*.csv')}
    need(set(files)=={f.name for f in ref.glob('*.csv')},'CSV list mismatch')
    return {fn:digest(obj)==digest(ref/fn) for fn,obj in sorted(files.items())}
def rebuild(checked,read_at,out):
    sys.path.insert(0,str(P))
    import one_profile,verify_sources,identify_eval,identify_batches,archived_scores,well_subsets
    import check_scores,check_identification
    need(not out.exists(),'Choose a new directory')
    out.mkdir(parents=True)
    report={'tool_outputs':{}}
    def tool(label,f,*a):
        buf=io.StringIO()
        with contextlib.redirect_stdout(buf):
            result=f(*a)
        report['tool_outputs'][label]=buf.getvalue().strip()
        print('Completed',label,flush=True)
        return result
    one=tool('one_profile',one_profile.run,checked,read_at)
    need(json.loads(json.dumps(one))==json.loads((BASE.parent/'verification/one_profile.json').read_bytes()),'One-profile result')
    for s,k in [(verify_sources,'source'),(identify_eval,'primary'),(identify_batches,'batches'),(archived_scores,'visible'),(well_subsets,'subsets')]:
        fn=s.rebuild if s==verify_sources else s.main
        tool(s.__name__,fn,checked,read_at,out/k)
    merge(out,out/'Row_matching',['primary','batches'])
    merge(out,out/'Archived_scores',['visible','subsets'])
    tests={}
    for s,k in [(check_identification,'Row_matching'),(check_scores,'Archived_scores')]:
        tool(s.__name__,s.verify,out/k)
        tests.update(compare(out/k,BASE.parent/'supplement'/k))
    for f in ('calibration.json','control_results.json','comparator_results.json'):
        tests[f]=digest(out/'source'/f)==digest(BASE/'inputs'/f)
    report['matches']=tests
    report['all_outputs_equal']=all(tests.values())
    report['script_sha256']=digest(Path(__file__))
    report['environment']=json.loads((out/'source/source_replay_report.json').read_bytes())
    with (out/'comparison.json').open('x',encoding='utf-8') as fp:json.dump(report,fp,indent=2)
    need(report['all_outputs_equal'],'At least one output differs at byte level. Inspect comparison.json and environment before interpreting differences.')
    print('All three principal source records and eleven extension CSV files match byte for byte.')
if __name__=='__main__':
    a=argparse.ArgumentParser(description=__doc__)
    a.add_argument('--input',required=True,type=Path);a.add_argument('--out',required=True,type=Path)
    p=a.parse_args()
    sys.path.insert(0,str(P))
    from verify_sources import fetcher
    src=p.input.resolve()
    out=p.out.resolve()
    need(not out.exists() and out!=src and not out.is_relative_to(src) and not out.is_relative_to(BASE.parent),
         'Choose a new directory outside the package and inputs')
    rebuild(*fetcher(src),out)
