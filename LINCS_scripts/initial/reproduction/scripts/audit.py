"""Read-only checks on input records. Uses no external services or original study files.
These functions were written after the source audit. Use matching source columns and preserve row order. No automatic repair.
"""
from math import isfinite
from hashlib import sha256
import json,re

def fingerprint(rows):
    """Fingerprint a specified order of JSON-serializable pairs, with typed keys."""
    digest = sha256()
    for row in rows:
        digest.update((json.dumps(row,ensure_ascii=False,allow_nan=False,
             separators=(',',':'),sort_keys=True)+'\n').encode('utf-8'))
    return digest.hexdigest()

def assess_matrix(ids, symbols, profiles, source, export_symbols, export_profiles, export, atol=1e-5):
    """Inputs are genes x profiles. Independently match profiles before calling.
    Source symbols must already have been resolved by stable gene ID. Do not join
    on a gene symbol alone. Returns diagnostics, never a corrected matrix.
    """
    def reject(s): return {'decision':s}
    n=len(ids); c=len(profiles)
    if n==0 or c==0 or not isfinite(atol) or atol<0: return reject('INVALID_SHAPE')
    ids=[str(i) for i in ids]
    if not all(re.fullmatch('[0-9]+',i) for i in ids):return reject('NONNUMERIC_ID')
    if len(set(map(int,ids)))!=n:return reject('DUPLICATE_ID')
    if len(set(profiles))!=c or any(not p for p in profiles):return reject('INVALID_PROFILES')
    if list(profiles)!=list(export_profiles):return reject('PROFILE_MISMATCH')
    if len(symbols)!=n or list(symbols)!=list(export_symbols) or any(not s for s in symbols):return reject('LABEL_MISMATCH')
    for matrix in (source,export):
        if len(matrix)!=n or any(len(row)!=c for row in matrix):return reject('INVALID_SHAPE')
        if any(not isfinite(x) for row in matrix for x in row):return reject('NONFINITE_VALUE')
    order=sorted(range(n),key=lambda j:int(ids[j]))
    def residual(idx):
        return [max(abs(float(export[i][col])-float(source[j][col]))
                    for i,j in enumerate(idx)) for col in range(c)]
    da=residual(range(n)); db=residual(order)
    def classify(a,b):
        if a and b: return 'NONIDENTIFIABLE'
        if a: return 'DISPLAYED_ONLY'
        if b: return 'NUMERIC_ONLY'
        return 'NEITHER'
    statuses=[classify(x<=atol,y<=atol) for x,y in zip(da,db)]
    return dict(decision=classify(max(da)<=atol,max(db)<=atol),
        profiles=profiles,displayed_max=da,numeric_max=db,by_profile=statuses,
        key_order_sha256=fingerprint(zip(ids,symbols)),source_sha256=fingerprint(zip(ids,source)),
        display_sha256=fingerprint(zip(ids,export)))


def cli():
    import csv,argparse,sys
    from pathlib import Path
    p=argparse.ArgumentParser(description='Compare a reference table to an export. Both TSVs use rows as features. Source has gene_id, symbol and one or more profile IDs. Export has symbol and the same profile headers.')
    p.add_argument('--reference',type=Path,required=True)
    p.add_argument('--export',type=Path,required=True)
    p.add_argument('--atol',type=float,default=1e-5)
    opts=p.parse_args()
    def read(path,skip):
        with path.open(encoding='utf-8-sig',newline='') as f:
            rd=csv.reader(f,delimiter='\t')
            header=next(rd);raw=list(rd)
        if not header[skip:] or any(len(z)!=len(header) for z in raw):raise ValueError('Invalid rectangular shape')
        if skip==2 and header[:2]!=['gene_id','symbol']:raise ValueError('Reference header')
        if skip==1 and header[0]!='symbol':raise ValueError('Export header')
        return header[skip:],[r[skip-1] for r in raw],[[float(x) for x in z[skip:]] for z in raw],[z[0] for z in raw]
    ph,sy,X,ids=read(opts.reference,2);pe,se,Y,_=read(opts.export,1)
    result=assess_matrix(ids,sy,ph,X,se,pe,Y,opts.atol)
    print(json.dumps(result,indent=2))
    if result['decision']!='DISPLAYED_ONLY':sys.exit(1)
if __name__=='__main__':cli()
