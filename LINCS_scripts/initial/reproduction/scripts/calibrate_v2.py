"""Additional integrity tests and stress calibrations. No random inference."""
from control_math import *
from itertools import combinations
import zlib,h5py
def uncompressed(h,stream):
    """Decode stored strings without sorting. Read each HDF5 data chunk as compressed bytes."""
    x=h['0/META/ROW/id']
    need(x.ndim==1 and x.dtype.kind=='S' and x.compression=='gzip' and not x.shuffle and not x.fletcher32,'Feature storage')
    pad=x.id.get_type().get_strpad()
    need(pad in (h5py.h5t.STR_NULLTERM,h5py.h5t.STR_NULLPAD,h5py.h5t.STR_SPACEPAD),'Unknown string padding')
    pchar=b' ' if pad==h5py.h5t.STR_SPACEPAD else b'\0'
    buf=[]
    for i in range(0,len(x),x.chunks[0]):
        ci=x.id.get_chunk_info_by_coord((i,))
        need(ci.filter_mask==0,'Uncompressed metadata block')
        stream.seek(ci.byte_offset)
        block=stream.read(ci.size)
        need(len(block)==ci.size,'Block bytes')
        s=zlib.decompress(block)
        size=x.dtype.itemsize
        buf.extend([s[j:j+size].rstrip(pchar).decode() for j in range(0,len(s),size)])
    normal=[v.decode() for v in x[:]]
    need(buf[:len(x)]==normal,'Raw axis differs')
    return normal
def digest_axis(ids):
    return [len(ids),len(set(ids)),int(ids==sorted(ids)),int(ids==sorted(ids,key=int)),int(np.sum(np.argsort(np.asarray(ids,dtype='int64'))!=np.arange(len(ids)))),sha(('\n'.join(ids)+'\n').encode())]
def inspect_catalogue(master,fac,block):
    tokens={'MCF7':['MCF7','MCF7.311'],'SKBR3':['SKBR3'],'HCC1806':['HCC1806.311'],'A375':['A375','A375.311'],'A549':['A549','A549.311'],'PC3':['PC3','PC3.311B'],'HEPG2':['HEPG2']}
    prior={z['batch'] for z in block}
    urls={z['persistent_id'] for z in master}
    mf=[z['persistent_id'] for z in master if z['batch'] in prior]
    need(set(mf)=={z['url'] for z in fac if z['panel']=='MF'},'Catalogue MF')
    cg=[];details=[]
    for g,ls in tokens.items():
        subset=[z for z in master if z['batch'].split('_')[1] in ls and not(g=='MCF7' and z['batch'] in prior)]
        b=sorted(set(z['batch'] for z in subset))
        a=[t for t in b if t.startswith('XPR')];c=[t for t in b if not t.startswith('XPR')]
        pick=sorted({a[0],c[0]} if a and c else {b[0],b[-1]})
        selected=[min(z['persistent_id'] for z in subset if z['batch']==k) for k in pick]
        details.append([g,len(subset),len(b),len(pick)])
        cg.extend(selected)
    need(set(cg)=={z['url'] for z in fac if z['panel']=='CG'},'Catalogue CG')
    tested={z['url'] for z in fac}
    need(tested<=urls,'Outside catalogue')
    return dict(rows=len(master),distinct_urls=len(urls),batches=len(set(z['batch'] for z in master)),checked=len(tested),mf=len(mf),cg=len(cg),cg_eligible=details)
def calibrate(ax,tids,sy,feat,fac,fetch,ctl,target,ctrl,draws=1000):
    idx={g:i for i,g in enumerate(ax)}
    align=np.array([idx[k] for k in tids])
    inv=np.argsort(np.argsort(np.asarray(ax,dtype='int64')))
    raw={};ties=[];panel=[]
    for z in fac:
        _,headers,X=parse(fetch(z),z['sha256'])
        for u in z['profiles']:
            if u not in ctl:continue
            val=X[:,headers.index(u)]
            if u in ctrl:raw[u]=val
            delta=np.abs(val-ctl[u])
            for i in np.flatnonzero(delta<=1e-5):
                ties.append([u,ax[i],ax[np.argsort(np.asarray(ax,dtype='int64'))[i]],float(delta[i]),int(delta[i]==0),feat[ax[i]]])
    need(len(raw)==26 and len(ties)==80,'Coverage or within-tolerance count')
    genes,T=symbol_matrix(tids,sy,[target[k] for k in sorted(target)])
    A=np.stack([ctl[k] for k in ctrl],axis=1)
    E=np.stack([raw[k] for k in ctrl],axis=1)
    T0=np.stack([target[k] for k in sorted(target)],axis=1)
    fixed=np.asarray([sy[k] for k in tids])
    names,first,ct=np.unique(fixed,return_index=True,return_counts=True)
    j=int(np.flatnonzero(ct>1)[0]);dups=np.flatnonzero(fixed==names[j])
    need(np.array_equal(genes,names) and len(dups)==2 and len(genes)==12327,'Gene ordering')
    def aggregate(X):
        q=X[align[first]].copy();q[j]=X[align[dups]].mean(axis=0)
        return np.round(q,10)
    def corr(y,x):return float(np.corrcoef(y,x)[0,1])
    dim=[]
    for setname,selector in [('all',np.arange(len(tids))),('landmark',[i for i,k in enumerate(tids) if feat[k]=='landmark'])]:
        t=T0.mean(axis=1)[selector]
        for tag,V in [('as_displayed',E),('source',A)]:
            v=V[align].mean(axis=1)[selector]
            dim.append([setname,tag,len(t),corr(t,v),corr(rankdata(t),rankdata(v)),float(np.sqrt(np.mean((t-v)**2)))])
    T=np.round(T,10);avg=T.mean(axis=1);vv=T.var(axis=1,ddof=1)/6
    def recipes(X):
        mu=X.mean(axis=1)
        return [np.log2(avg/(mu+.001)+.001),(avg-mu)/np.sqrt(vv+X.var(axis=1,ddof=1)/X.shape[1])]
    def precalc(v):
        rr=rankdata(v);rr-=rr.mean()
        rr/=np.sqrt(np.sum(rr*rr))
        sel,t=extremes(v,100,genes)
        return (rr,sel,max(n for n,_,_ in t))
    def compare(u,v):
        x,y=u[1],v[1];m=len(x[0]&y[0])+len(x[1]&y[1])
        return [len(x[2]&y[2]),m,float(np.sum(u[0]*v[0])),max(u[2],v[2])]
    def list_scores(values):return [precalc(v) for v in recipes(values)]
    wells=sorted(set(q.rsplit(':',1)[1] for q in ctrl))
    need(len(wells)==9,'Well units')
    methods=['ratio','welch']
    D,F=aggregate(A),aggregate(E)
    ref=list_scores(D)
    records=[];cfgs=[]
    def record(a,b,design,i,n1,n2):
        for method,x,y in zip(methods,a,b):
            records.append([design,i,n1,n2,method,*compare(x,y)])
    record(ref,list_scores(F),'observed',0,26,26)
    for i,subset in enumerate(combinations(wells,4),1):
        a=np.array([q.rsplit(':',1)[1] in subset for q in ctrl])
        n=int(a.sum());cfgs.append([i,','.join(subset),n,26-n])
        first4=list_scores(D[:,a]);last5=list_scores(D[:,~a])
        record(first4,last5,'split',i,n,26-n)
        record(first4,list_scores(F[:,a]),'same_four',i,n,n)
        record(last5,list_scores(F[:,~a]),'same_five',i,26-n,26-n)
    rg=np.random.Generator(np.random.PCG64(20261218))
    for j0 in range(1,draws+1):
        ip=rg.permutation(A.shape[0])
        record(ref,list_scores(aggregate(A[ip])),'permuted',j0,26,26)
    return dict(small=sorted(ties),mean_agreement=dim,calibration=records,split_keys=cfgs,iterations=draws,seed=20261218)
