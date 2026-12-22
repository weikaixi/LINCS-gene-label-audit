"""Local and source-replay diagnostics from the same reference axes and verified export objects."""
from pathlib import Path
import numpy as np
from scipy.stats import rankdata
from control_math import *
def rho(x,y):return float(np.corrcoef(rankdata(x),rankdata(y))[0,1])
def rms(x,y):return float(np.sqrt(np.mean((x-y)**2)))
def top(x,k,ids):
    v=np.abs(x)
    order=np.lexsort((ids,-v))
    return set(order[:k].tolist()),int(np.sum(v==v[order[k-1]]))
def signal(ax,sy,rawfiles,readf,xfiles,cvals,tids,tcells,allT,traces,feat,staged,elig):
    idx={g:i for i,g in enumerate(ax)}
    perm=np.argsort(np.asarray(ax,dtype='int64'))
    inv=np.argsort(perm)
    ac=np.asarray(ax)
    lm=np.array([i for i,g in enumerate(ax) if feat[g]=='landmark'])
    valid=sorted(cvals)
    orig={};bybatch=defaultdict(list);ds=[]
    pairlist={};align=set()
    for f in rawfiles:
        sym,cols,q=parse(readf(f),f['sha256'])
        for u in f['profiles']:
            if u not in cvals:continue
            val=q[:,cols.index(u)]
            orig[u]=val
            if f['panel']=='MF':bybatch[u.split('_X')[0]].append(u)
    need(set(orig)==set(valid) and len(lm)==978,'Profile/feature checkpoint')
    bybatch={k:sorted(v) for k,v in bybatch.items()}
    at=np.asarray(tids);it=np.array([idx[g] for g in tids])
    ti=np.argsort(at.astype('int64'))
    lm2=np.array([i for i,g in enumerate(at) if feat[g]=='landmark'])
    lm1=lm2[lm2<1000]
    need(len(lm1)==197 and len(lm2)==978,'Landmark subsets')
    areas={'block':np.arange(1000),'block_landmarks':lm1,'all_landmarks':lm2}
    for u in valid:
        x=orig[u];y=cvals[u]
        e=np.abs(x-y);r=np.abs(x-y[perm])
        ds.append([u,ac[e.argmax()],ac[perm[e.argmax()]],ac[r.argmax()],float(e[lm].max()),int(np.sum(e[lm]>1e-5)),float(r[lm].max()),rho(x,y),rho(x[lm],y[lm])])
    moved=sum(sy[g]!=sy[h] for g,h in zip(ax,ac[perm]))
    checks=[];pairs=[];sensitivity=[];features=[];batches=set();n=0
    for f in xfiles:
        sym,cols,q=parse(readf(f),f['sha256'])
        need(sym==[sy[e] for e in tids] and cols==f['profiles'],'Target labels or header')
        ids=f['batch']
        batches.add(ids)
        controls=bybatch[ids]
        C=np.column_stack([orig[k][it] for k in controls])
        S=np.column_stack([cvals[k][it] for k in controls])
        need(np.isfinite(q).all() and len(controls)>=2,'Inputs')
        base_id=f['url'].split('/')[-1][:-7]
        keep=[i for i,u in enumerate(cols) if elig[u]]
        need(keep,'Fixed sensitivity has no targets')
        for j,u in enumerate(cols):
            y=tcells[u];e=np.abs(y-q[:1000,j])
            need(np.isfinite(e).all() and e.max()<=1e-6,'Target block')
            checks.append([u,ids,f['perturbation'],int(elig[u]),len(e),float(e.max()),int(np.sum(e>1e-6)),float(e[lm1].max()),base_id])
        for a1,jj in [('all',list(range(len(cols)))),('eligible',keep)]:
            v=q[:,jj]
            m=np.median(v,axis=1)
            cm,sm=np.median(C,axis=1),np.median(S,axis=1)
            for tag,I in areas.items():
                dex=rho(cm[I],m[I]);dra=rho(sm[I],m[I])
                p=[base_id,ids,f['perturbation'],a1,tag,len(jj),len(controls),len(I),dex,dra,dra-dex,rms(cm[I],m[I]),rms(sm[I],m[I])]
                pairs.append(p)
                if tag=='all_landmarks':continue
                h=v[I,:].mean(axis=1)-C[I,:].mean(axis=1)
                g=v[I,:].mean(axis=1)-S[I,:].mean(axis=1)
                ck=rho(g,h);ndif=int(np.sum(np.sign(g)!=np.sign(h)))
                for k in ([25,50,100,200] if tag=='block' else [20]):
                    X,n1=top(h,k,at[I]);Y,n2=top(g,k,at[I])
                    sensitivity.append([*p[:8],k,ck,ndif,len(X&Y),n1,n2])
    need(len(batches)==11 and len(checks)==82,'Comparator denominator')
    se=[];controls=[];rq=[];groups=defaultdict(int)
    # This fixed order can be constructed before observing any values.
    rank=sorted((int(j) for j in lm),key=lambda j:sha(ax[j].encode()))
    ordered=list(valid);sx=np.stack([orig[u] for u in ordered]);sy1=np.stack([cvals[u] for u in ordered])
    wrong=np.roll(sy1,-1,axis=0)
    fulltg=sorted(allT);zy1=np.stack([allT[u] for u in fulltg]);zy2=np.stack([traces[u] for u in fulltg])
    yt={x:i for i,x in enumerate(tids)}
    staged=sorted(staged,key=lambda z:z[0])
    for m in [1,2,4,8,16,32,64,128,256,978]:
        ix=np.array(rank[:m]);jx=np.array([yt[ax[i]] for i in ix])
        for name,x,d,a,threshold in [
          ('ctl_original',sx[:,ix],sy1[:,ix],sy1[:,perm[ix]],1e-5),
          ('ctl_inverse',sx[:,inv[ix]],sy1[:,ix],sy1[:,perm[ix]],1e-5),
          ('wrong_profile',sx[:,ix],wrong[:,ix],wrong[:,perm[ix]],1e-5),
          ('xpr',zy1[:,jx],zy2[:,jx],zy2[:,ti[jx]],1e-6)]:
            direct=np.abs(x-d).max(axis=1)<=threshold
            alternate=np.abs(x-a).max(axis=1)<=threshold
            se.append([m,name,len(x),int(sum(direct&~alternate)),int(sum(alternate&~direct)),int(sum(direct&alternate)),int(sum(~direct&~alternate))])
    first='XPR008_MCF7.311_96H_X1_B35:A22'
    o=orig[first];y=cvals[first]
    lo,hi=np.floor(min(o.min(),y.min())),np.ceil(max(o.max(),y.max()))
    edges=np.arange(lo,hi+.125,.25)
    for mode,x in [('source',y),('numeric',y[perm])]:
        H,x0,x1=np.histogram2d(x,o,bins=[edges,edges])
        need(H.sum()==len(x),'Binning')
        for i,j in zip(*H.nonzero()):
            rq.append([mode,float(x0[i]+.125),float(x1[j]+.125),int(H[i,j])])
    pairs_sorted=sorted(pairs)
    # Classify missing/incorrect order under an arbitrary cohort-wide permutation.
    # This synthetic case is expressly excluded from the empirical denominators.
    local=sorted(set(range(len(ax)))-set(rank))[0]
    z=y.copy();z[local]+=1.
    test=dict(gene=ax[local],defect=1.0,examined=len(rank),panel_result=bool(np.allclose(z[rank],y[rank],rtol=0,atol=1e-5)),full_result=bool(np.allclose(z,y,rtol=0,atol=1e-5)))
    need(test['panel_result'] and not test['full_result'],'Localized synthetic error')
    return dict(perturbation_checks=sorted(checks),comparisons=pairs_sorted,contrast=sorted(sensitivity),order_tests=se,
        landmark_detail=ds,moved_symbols=moved,ordered_landmarks=[ax[j] for j in rank],example_bins=rq,
        example_edges=[float(lo),float(hi)],example=first,synthetic=test,full_anchor_n=len(staged),source_controls_by_batch={b:len(c) for b,c in sorted(bybatch.items())})
