"""Three descriptive checks on two paired, finite, identifier-preserving numeric tables.

The numerical map is computed without consulting the complete-row comparator.
No files are changed. This program is a convenience interface added after analysis.
It does not replace the scripts that produced the study tables.
"""
import argparse, csv, hashlib, json, math, sys
from pathlib import Path
from collections import Counter
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parent/'cross'/'companion'))
import paired_check as pc

def digest(f):
    h=hashlib.sha256()
    with f.open('rb') as source:
        for chunk in iter(lambda:source.read(1<<20),b''):
            h.update(chunk)
    return h.hexdigest()

def screen(ref, export, anchors, tol):
    a,p,x=ref
    b,q,y=export
    if any(n.strip()!=n for n in p+q+anchors):
        raise ValueError('Whitespace on identifier')
    with np.errstate(over='ignore'):
        z=pc.check(ref,export,anchors,tol)
    if not math.isfinite(z['declared_max']):
        raise ValueError('Residual overflow')
    mm=z['position_check']
    # Align columns by their explicit unique keys, never by the input position.
    jq={k:i for i,k in enumerate(q)}
    xx=np.ascontiguousarray(x,dtype='<f8')
    yy=np.ascontiguousarray(y[:,[jq[n] for n in p]],dtype='<f8')
    def key(mat):
        return [hashlib.sha256(row.tobytes()).digest() for row in mat]
    hx,hy=key(xx),key(yy)
    cx,cy=Counter(hx),Counter(hy)
    single={h:i for i,h in enumerate(hx) if cx[h]==1}
    full=np.full(len(hy),-1,dtype=int)
    for j,h in enumerate(hy):
        if cy[h]==1 and h in single:
            i=single[h]
            if not np.array_equal(xx[i],yy[j]):
                raise ValueError('Equality check failed after exact lookup')
            full[j]=i
    refindex={n:i for i,n in enumerate(a)}
    declared=np.array([refindex[k] for k in b])
    fitted=np.asarray(mm['export_to_reference'])
    both=(fitted>=0)&(full>=0)
    full_ok=full>=0
    return dict(schema='paired-comparison.1',decision=z['decision'],
        rows=len(a),profiles=len(p),absolute_tolerance=tol,
        by_id=dict(tested=z['declared_entries'],above=z['declared_exceedances']),
        exact_full=dict(assigned=int(full_ok.sum()),different_id=int(((full!=declared)&full_ok).sum()),
            unresolved=int((~full_ok).sum()),held_test=None),
        by_subset=dict(n_fit=len(anchors),n_held=len(p)-len(anchors),counts=mm['counts'],
            different_id=z['key_conflicts_among_assigned'],tested=mm['entries_tested'],
            above=mm['entries_above_tolerance'],status=mm['status']),
        paired_by_both=int(both.sum()),different_map_on_overlap=int((both&(fitted!=full)).sum()),
        scope='Supplied keys and scale only. No correction applied. Whole rows use all columns. Agreement cannot rule out a shared upstream error.')

def execute(paths, tol):
    if not math.isfinite(tol) or tol<0:
        raise ValueError('Bad tolerance')
    before={n:digest(f) for n,f in paths.items()}
    z=screen(pc.read(paths['reference']),pc.read(paths['export']),
        paths['anchors'].read_text(encoding='utf-8-sig').splitlines(),tol)
    if before!={n:digest(f) for n,f in paths.items()}:
        raise ValueError('Input changed')
    return dict(input_sha256=before,**z)

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    keys=['reference','export','anchors']
    for k in keys:
        parser.add_argument('--'+k,required=True,type=Path)
    parser.add_argument('--atol',required=True,type=float)
    args=parser.parse_args()
    try:
        res=execute({k:getattr(args,k) for k in keys},args.atol)
    except (ValueError,TypeError,OSError,IndexError,csv.Error,OverflowError,KeyError,StopIteration) as e:
        print(json.dumps(dict(decision='INPUT_REJECTED',category=type(e).__name__,reason='Check numeric scale, tolerance, IDs, table dimensions, anchors and file access.')))
        return 2
    print(json.dumps(res,allow_nan=False,indent=2))
    return 0 if res['decision']=='ALIGNED_ON_TESTED_PAIRS' else 1
if __name__=='__main__':
    sys.exit(main())
