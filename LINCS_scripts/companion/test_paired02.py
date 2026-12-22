"""Engineered tests only. Not estimates of sensitivity or population frequency."""
from pathlib import Path
from tempfile import TemporaryDirectory
import sys, csv, io, json
sys.path.insert(0,str(Path(__file__).resolve().parent))
from paired_check import audit
# Nine distinct declared expectations, specified before running.
tests=[
 ('unchanged','ALIGNED_ON_TESTED_PAIRS'),('rows_moved_with_keys','ALIGNED_ON_TESTED_PAIRS'),
 ('columns_moved_with_ids','ALIGNED_ON_TESTED_PAIRS'),('keys_swapped_only','REVIEW_CONFLICT'),
 ('values_shifted_only','REVIEW_CONFLICT'),('held_value_changed','REVIEW_CONFLICT'),
 ('tied_rows','UNRESOLVED'),('duplicate_key','INPUT_REJECTED'),
 ('same_error_both_sides','ALIGNED_ON_TESTED_PAIRS')]
def emit(path,keys,ids,arr):
    with path.open('w',encoding='utf-8',newline='') as f:
        w=csv.writer(f,delimiter='\t',lineterminator='\n')
        w.writerow(['feature_id']+ids)
        w.writerows([[k]+x for k,x in zip(keys,arr)])
def case(folder,k):
    src=['gA','gB','gC','gD'];dst=src.copy()
    p=['v1','v2','v3','v4'];q=p.copy()
    x=[[2,3,6,5],[6,9,3,8],[6,2,7,5],[8,4,0,9]]
    y=[r.copy() for r in x]
    if k=='rows_moved_with_keys':dst.reverse();y.reverse()
    if k=='columns_moved_with_ids':q.reverse();y=[r[::-1] for r in y]
    if k in ('keys_swapped_only','same_error_both_sides'):dst[:2]=dst[1::-1]
    if k=='same_error_both_sides':src=dst.copy()
    if k=='values_shifted_only':y=y[1:]+y[:1]
    if k=='held_value_changed':y[0][3]+=1
    if k=='tied_rows':x[0]=x[1].copy();y[0]=y[1].copy()
    if k=='duplicate_key':dst[0]=dst[1]
    paths={name:folder/(name+'.tsv') for name in ['reference','export','anchors']}
    emit(paths['reference'],src,p,x);emit(paths['export'],dst,q,y)
    paths['anchors'].write_text('v1\nv2\n',encoding='utf8')
    try:return audit(paths,1e-5)
    except ValueError as exc:
        if k!='duplicate_key' or 'repeated feature key' not in str(exc):raise
        return dict(decision='INPUT_REJECTED')
def perform():
    data=[]
    for k,e in tests:
        with TemporaryDirectory() as tmp:r=case(Path(tmp),k)
        if r['decision']!=e:raise AssertionError((k,r['decision'],e))
        m=r.get('position_check',{})
        data.append(dict(scenario=k,expected=e,observed=r['decision'],values_only=m.get('status','NA'),
             key_conflicts=r.get('key_conflicts_among_assigned','NA'),coverage=m.get('coverage','NA')))
    f=io.StringIO();w=csv.DictWriter(f,fieldnames=list(data[0]),delimiter='\t',lineterminator='\n')
    w.writeheader();w.writerows(data);return f.getvalue()
if __name__=='__main__':print(perform(),end='')
