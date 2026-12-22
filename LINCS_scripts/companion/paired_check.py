"""Label-aware audit. Input: UTF-8 TSV, feature_id then all distinct paired profile IDs.
No data edits. A partial mapping is never used to emit repaired data. Command exit 0
requires a full numerical correspondence and agreement of explicit feature IDs.
1 means investigate. 2 means invalid input. Use stable IDs, never ambiguous symbols.
"""
from pathlib import Path
import argparse, csv, hashlib, io, json, math, sys
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parent))
import match_rows

def read(x):
    ids, a = match_rows.read(x)
    with x.open(encoding='utf-8-sig', newline='') as f:
        rows=csv.reader(f,delimiter='\t', strict=True)
        next(rows)
        keys=[r[0] for r in rows]
    if len(set(keys))!=len(keys) or len(keys)!=a.shape[0] or any(k.strip()!=k or not k for k in keys):
        raise ValueError('Non-unique, padded, missing or empty feature ID')
    return keys, ids, a

def check(ref, exp, anchors, tol):
    a,p,x=ref
    b,q,y=exp
    if set(a)!=set(b):
        raise ValueError('Feature key sets differ. Resolve versions and namespaces first.')
    # This first stage has no access to the feature keys.
    z=match_rows.run((p,x),(q,y),anchors,tol)
    src={k:i for i,k in enumerate(a)}
    declared=np.asarray([src[k] for k in b])
    j={k:i for i,k in enumerate(p)}
    residual=np.abs(x[declared][:,[j[k] for k in q]]-y)
    match=np.asarray(z['export_to_reference'])
    conflict=(match>=0)&(match!=declared)
    n=int((residual>tol).sum())
    if n or conflict.any():decision='REVIEW_CONFLICT'
    elif z['status'] in ('COMPLETE_IDENTITY','COMPLETE_PERMUTATION'):decision='ALIGNED_ON_TESTED_PAIRS'
    else:decision='UNRESOLVED'
    return dict(decision=decision,declared_entries=int(residual.size),declared_exceedances=n,
        declared_max=float(residual.max()),key_conflicts_among_assigned=int(conflict.sum()),
        position_check=z,scope='Only the supplied pairs and scale. Does not detect shared upstream mistakes.')
def audit(paths,atol):
    def hashes():return {k:hashlib.sha256(v.read_bytes()).hexdigest() for k,v in paths.items()}
    dig=hashes()
    z=check(read(paths['reference']),read(paths['export']),
        paths['anchors'].read_text(encoding='utf-8-sig').splitlines(),atol)
    if dig!=hashes():raise ValueError('Input changed')
    return dict(sha256=dig,**z)
if __name__=='__main__':
    a=argparse.ArgumentParser(description=__doc__)
    for k in ('reference','export','anchors'):a.add_argument('--'+k,type=Path,required=True)
    a.add_argument('--atol',type=float,required=True)
    v=a.parse_args()
    try:
        r=audit({k:getattr(v,k) for k in ('reference','export','anchors')},v.atol)
        print(json.dumps(r,allow_nan=False,indent=2))
    except (ValueError,OSError,IndexError,csv.Error) as e:
        print(json.dumps(dict(decision='INPUT_REJECTED',reason=str(e))))
        sys.exit(2)
    sys.exit(0 if r['decision']=='ALIGNED_ON_TESTED_PAIRS' else 1)
