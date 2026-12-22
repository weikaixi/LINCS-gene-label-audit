"""Conservative row matching by paired anchor values, without labels or sort keys.

The input arrays are 2-D, with matching columns for the same profiles on the
same scale. Missing, ambiguous and competing candidates stay unassigned (-1).
No files or records are modified. See identification_plan.md for the design.
"""
import numpy as np
from collections import Counter
import math

def _pair(reference, exported):
    x,y=np.asarray(reference,dtype=np.float64),np.asarray(exported,dtype=np.float64)
    if x.ndim!=2 or x.shape!=y.shape or min(x.shape)<1:raise ValueError('Two equal, nonempty shapes required')
    if not(np.isfinite(x).all() and np.isfinite(y).all()):raise ValueError('Nonfinite coordinate')
    return x,y

def infer(reference,exported,tolerance=1e-5):
    """Return mutually unique export-to-reference positions and candidate counts.

    Search a closed interval on the first coordinate, extending by one floating
    point step on each side before checking every absolute residual explicitly.
    Candidate lists are neither scored nor resolved with an arbitrary tie rule.
    Runtime may be quadratic for very low-complexity data.
    """
    x,y=_pair(reference,exported)
    if not math.isfinite(tolerance) or tolerance<0:raise ValueError('Tolerance must be finite and nonnegative')
    n=len(x);order=np.argsort(x[:,0],kind='stable')
    a=x[order,0];b=y[:,0]
    with np.errstate(over='ignore'):
        width=np.nextafter(float(tolerance),np.inf)
        lo=np.searchsorted(a,np.nextafter(b-width,-np.inf),side='left')
        hi=np.searchsorted(a,np.nextafter(b+width,np.inf),side='right')
    degree=np.zeros(n,dtype='int64');reach=degree.copy()
    hit=np.full(n,-1,dtype='int64')
    for j in range(n):
        group=order[lo[j]:hi[j]]
        if not len(group):continue
        with np.errstate(over='ignore'):
            options=group[np.all(np.abs(x[group]-y[j])<=tolerance,axis=1)]
        degree[j]=len(options)
        reach[options]+=1
        if degree[j]==1:hit[j]=options[0]
    pos=np.flatnonzero(hit>=0)
    hit[pos[reach[hit[pos]]!=1]]=-1
    counts=dict(unique=int((hit>=0).sum()),no_candidate=int((degree==0).sum()),
                multiple=int((degree>1).sum()),competing=int(((degree==1)&(hit<0)).sum()))
    assert sum(counts.values())==n
    return hit,counts

def transfer(reference,exported,index,tolerance=1e-5):
    """Evaluate an already chosen partial map on disjoint profile columns."""
    x,y=_pair(reference,exported)
    p=np.asarray(index);use=np.flatnonzero(p>=0)
    if p.ndim!=1 or p.dtype.kind not in 'iu' or len(p)!=len(x) or np.any(p>=len(x)) or np.any(p<-1) or len(use)!=len(np.unique(p[use])):
        raise ValueError('Invalid or conflicting assignment')
    if not math.isfinite(tolerance) or tolerance<0:raise ValueError('Bad threshold')
    if len(use)==0:return [None for _ in range(x.shape[1])]
    err=np.abs(y[use]-x[p[use]])
    return list(zip(map(int,(err>tolerance).sum(axis=0)),map(float,err.max(axis=0))))

def test():
    # Entirely constructed checks. The matching routine never sees a stable ID.
    X=np.array([[1.,10.],[1.,20.],[3.,5.],[4.,5.]])
    pos=[3,0,2,1]
    q,c=infer(X,X[pos],0)
    assert q.tolist()==pos and c['unique']==4
    q1,c1=infer(X[:,:1],X[pos,:1],0)
    assert c1['multiple']==2 and c1['unique']==2
    z=X.copy();z[2,0]=10.;assert infer(X,z,0)[1]['no_candidate']==1
    z=X.copy();z[1]=z[0];assert infer(X,z,0)[1]['competing']==2
    assert transfer(X,X[pos],q,0)==[(0,0.),(0,0.)]
    assert transfer(X,X,q,0)[0][0]>0
    assert infer([[0.],[1.]],[[.125],[.875]],.125)[1]['unique']==2
    assert infer([[0.],[.2]],[[.1],[0.]],.1)[1]==dict(unique=0,no_candidate=0,multiple=1,competing=1)
    assert transfer(X,X,[-1]*4,0)==[None,None]
    for f in [lambda:infer(X,X[:,0]),lambda:infer(X,X,-1),lambda:infer(X,X*np.nan),lambda:transfer(X,X,[1]*4)]:
        try:f()
        except ValueError:pass
        else:raise AssertionError('Rejection test failed')
    # A brute-force comparison covers near-equalities, mixed ambiguities and negatives.
    rg=np.random.default_rng(1284)
    for d in [1,2,4]:
        for tol in (0.,.1,.19):
            v=rg.integers(-15,16,size=(51,d))/10
            w=v[rg.permutation(51)].copy();w[:6]+=.1
            g=(np.abs(v[None,:,:]-w[:,None,:])<=tol).all(2)
            qi=[int(a.argmax()) if a.sum()==1 and int(g[:,a.argmax()].sum())==1 else -1 for a in g]
            assert infer(v,w,tol)[0].tolist()==qi
    print('Synthetic row matching and brute-force comparisons passed.')

if __name__=='__main__':test()
