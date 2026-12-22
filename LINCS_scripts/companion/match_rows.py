"""Check row correspondence without assuming an ordering of feature labels.

Each UTF-8 TSV has feature_id then paired profile identifiers. First-column keys
are used only for uniqueness and audit digests. The anchor list has one complete
profile ID per line, no header. Every remaining column is held out. The program
prints JSON with zero-based row indices only. It never writes a corrected table.
"""
from pathlib import Path
import csv, json, hashlib, sys, argparse, math
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parent))
from identify import infer,transfer

def read(path):
    with path.open('r',encoding='utf-8-sig',newline='') as f:
        r=csv.reader(f,delimiter='\t',strict=True)
        hdr=next(r,None)
        if not hdr or hdr[0]!='feature_id' or len(hdr)<3:
            raise ValueError('Require feature_id followed by at least two profile columns')
        names=hdr[1:]
        if len(set(names))!=len(names) or any(not x.strip() for x in names):
            raise ValueError('Duplicate or empty profile ID')
        keys=set()
        rows=[]
        for i,row in enumerate(r,2):
            if len(row)!=len(hdr):
                raise ValueError('Non-rectangular table')
            if not row[0].strip() or row[0] in keys:
                raise ValueError('Empty or repeated feature key. Supply a distinct stable record key per row.')
            keys.add(row[0])
            rows.append([float(x) for x in row[1:]])
    if not rows:raise ValueError('Empty table')
    a=np.asarray(rows,dtype='float64')
    if not np.all(np.isfinite(a)):raise ValueError('Non-finite entries are unsupported')
    return names,a

def run(input1,input2,ids,tol):
    if not math.isfinite(tol) or tol<0:raise ValueError('Invalid absolute tolerance')
    if not ids or any(not x.strip() for x in ids) or len(set(ids))!=len(ids):
        raise ValueError('Missing or repeated anchor ID')
    p,x=input1
    q,y=input2
    if x.shape!=y.shape or set(p)!=set(q):
        raise ValueError('Reference and export need equal dimensions and profile ID sets')
    if not set(ids)<set(p):
        raise ValueError('All anchors must exist and at least one separate validation profile is required')
    rest=[k for k in p if k not in ids]
    def pick(names,arr,items):
        j={name:i for i,name in enumerate(names)}
        return arr[:,[j[k] for k in items]]
    m,c=infer(pick(p,x,ids),pick(q,y,ids),tol)
    errs=transfer(pick(p,x,rest),pick(q,y,rest),m,tol)
    wrong=int(np.count_nonzero((m>=0)&(m!=np.arange(len(m)))))
    n=len(m)
    failures=sum(z[0] for z in errs) if c['unique'] else None
    status=('UNRESOLVED' if not c['unique'] else 'TRANSFER_FAILED' if failures else
            'PARTIAL_TRANSFER' if c['unique']!=n else
            'COMPLETE_PERMUTATION' if wrong else 'COMPLETE_IDENTITY')
    return dict(status=status,feature_rows=n,anchors=len(ids),held_profiles=len(rest),absolute_tolerance=tol,
          coverage=c['unique']/n,counts=c,displaced_among_unique=wrong,entries_tested=c['unique']*len(rest),
          entries_above_tolerance=failures,by_held_profile_in_reference_order=errs,export_to_reference=m.tolist(),
          note='-1 marks unassigned rows. Held profiles are in reference header order excluding anchors. Each pair is violations and maximum residual. A partial mapping never certifies the full table.')

def main():
    a=argparse.ArgumentParser(description=__doc__)
    for s in ('reference','export','anchors'):a.add_argument('--'+s,type=Path,required=True)
    a.add_argument('--atol',type=float,required=True)
    op=a.parse_args()
    def fingerprints():
        out={}
        for k in ('reference','export','anchors'):
            h=hashlib.sha256()
            with getattr(op,k).open('rb') as f:
                for b in iter(lambda:f.read(1024*1024),b''):h.update(b)
            out[k]=h.hexdigest()
        return out
    before=fingerprints()
    result=run(read(op.reference),read(op.export),op.anchors.read_text(encoding='utf-8-sig').splitlines(),op.atol)
    if fingerprints()!=before:raise ValueError('Source file changed while being checked')
    result['input_sha256']=before
    print(json.dumps(result,allow_nan=False,indent=2))
    if result['status']!='COMPLETE_IDENTITY':sys.exit(1)
if __name__=='__main__':main()
