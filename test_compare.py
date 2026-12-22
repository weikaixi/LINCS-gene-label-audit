"""Synthetic regression only. Verify against explicit candidate sets, no network."""
from pathlib import Path
from itertools import permutations
import sys, tempfile, subprocess, json, hashlib, collections
import numpy as np
folder=Path(__file__).resolve().parent
sys.path.insert(0,str(folder))
import compare_release as u
assert __debug__
def pure(A,B,keys,cols,x,y,k,h,tol):
    # Align in the explicitly supplied order, then evaluate every row pair.
    pool=[{i for i in range(len(x)) if all(abs(float(x[i,c])-float(y[j,c]))<=tol for c in k)} for j in range(len(y))]
    cand=[{i for i in range(len(x)) if all(float(x[i,c])==float(y[j,c]) for c in range(len(cols)))} for j in range(len(y))]
    def mutual(opts):
        return {j:i for j,s in enumerate(opts) if len(s)==1 for i in s if sum(i in group for group in opts)==1}
    m=mutual(pool)
    e=mutual(cand)
    z=u.screen((keys,cols,x),(B,A,y[:,[cols.index(v)for v in A]]),[cols[c]for c in k],tol)
    direct=sum(abs(float(x[keys.index(B[j]),c])-float(y[j,c]))>tol for j in range(len(y))for c in range(len(cols)))
    assert z['by_id']==dict(tested=x.size,above=direct)
    assert z['by_subset']['counts']['unique']==len(m)
    assert z['by_subset']['different_id']==sum(keys[i]!=B[j] for j,i in m.items())
    assert z['by_subset']['tested']==len(m)*len(h)
    assert z['by_subset']['above']==(sum(abs(float(x[i,c])-float(y[j,c]))>tol for j,i in m.items() for c in h) if m else None)
    assert z['exact_full']['assigned']==len(e) and z['exact_full']['held_test'] is None
    assert z['exact_full']['different_id']==sum(keys[i]!=B[j]for j,i in e.items())
    assert z['paired_by_both']==len(m.keys() & e.keys())
    assert z['different_map_on_overlap']==sum(e[j]!=m[j]for j in e.keys() & m.keys())
    return z['decision']
def controls():
    keys=list('abc');cols=list('ijk');ans=collections.Counter()
    x=np.array([[0,1,7],[0,2,8],[4,2,8]],float)
    for order in permutations(range(3)):
        for labels in permutations(keys):
            for col in permutations(cols):
                for block in (False,True):
                    y=x[list(order)].copy()
                    if block:y[:,2]=x[:,2]
                    for k,h in [([0],[1,2]),([0,1],[2])]:
                        ans[pure(list(col),list(labels),keys,cols,x,y,k,h,0.)]+=1
    assert sum(ans.values())==864
    # TSV command line, including malformed inputs. Output must omit input rows.
    a='feature_id\ti\tj\tk\na\t0\t1\t7\nb\t0\t2\t8\nc\t4\t2\t8\n'
    ok='i\nj\n'
    cases=[(a,ok,'0',0),(a,'i\n','0',1),
        (a.replace('a\t0','a\t0.000001'),ok,'1e-5',0),
        (a.replace('a\t0','a\t0.02'),ok,'1e-5',1),
        (a.replace('b\t0','a\t0'),ok,'0',2),
        (a.replace('b\t0','b\tNaN'),ok,'0',2),(a,ok,'-1',2),(a,ok,'nan',2),
        (a,'i\nj\nk\n','0',2),(a,'i\ni\n','0',2),(a.replace('c\t4','z\t4'),ok,'0',2),
        (a.replace('i\tj','i\ti'),ok,'0',2),(a.replace('a\t0',' a\t0'),ok,'0',2)]
    with tempfile.TemporaryDirectory() as w:
        root=Path(w)
        for exp,anc,tol,expected in cases:
            cmd=[sys.executable,'-I','-B',str(folder/'compare_release.py'),'--atol',tol]
            for label,t in [('reference',a),('export',exp),('anchors',anc)]:
                f=root/label
                f.write_bytes(t.encode())
                cmd.extend(['--'+label,str(f)])
            r=subprocess.run(cmd,capture_output=True,encoding='utf-8',cwd=root)
            assert r.returncode==expected,(r.returncode,expected,r.stderr[:90])
            d=json.loads(r.stdout)
            assert 'export_to_reference' not in r.stdout
            if expected==2:assert d['decision']=='INPUT_REJECTED'
            else:assert d['input_sha256']['export']==hashlib.sha256(exp.encode()).hexdigest()
    print('Synthetic only. Exhaustive grid',sum(ans.values()),dict(ans),'CLI tests',len(cases),'passed.')
if __name__=='__main__':controls()
