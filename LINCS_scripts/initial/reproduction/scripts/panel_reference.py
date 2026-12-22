"""Conditional permutations for the 27 files, paired batch denominators and ambiguity check."""
from pathlib import Path
import sys,hashlib,io,zlib,csv,json,argparse,collections
import numpy as np
import h5py
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE))
from verify_sources import S,AUX,BASE,get,fetcher,need,sha,RangeFile
from control_math import parse,write,gene_map
from calibrate_v2 import uncompressed
def main(checked,read_at,dest):
    dest.mkdir(exist_ok=False,parents=True)
    ant=checked('auxiliary/geneinfo_beta.txt',AUX['geneinfo_beta.txt'])
    sy=gene_map(ant)
    feat={r['gene_id']:r['feature_space'] for r in csv.DictReader(io.StringIO(ant.decode('utf-8-sig')),delimiter='\t')}
    catalog=checked('auxiliary/L1000_Controls.tsv',AUX['L1000_Controls.tsv'])
    rows=list(csv.DictReader(io.StringIO(catalog.decode('utf-8-sig')),delimiter='\t'))
    batches={r['persistent_id']:r['batch'] for r in rows}
    need(len(batches)==12238 and len(set(batches.values()))==1101,'Catalogue')
    def axis(k):
        stream=RangeFile(S[k]['bytes'],[(a,read_at(k,a,b,d))for a,b,d in S['metadata_'+k]])
        with h5py.File(stream,'r')as h:
            r=uncompressed(h,stream);idx={v.decode():j for j,v in enumerate(h['0/META/COL/id'][:])}
        return r,idx
    C,ci=axis('control');T,ti=axis('target')
    need(len(set(C))==12328 and set(C)==set(T),'Axis')
    source={}
    for lo,hi,d,ps in S['ranges']:
        data=read_at('control',lo,hi,d)
        for j,k in enumerate(ps):
            need(lo+j*12328*8==6003+ci[k]*12328*8,'Offset')
            value=np.frombuffer(data,dtype='<f8',count=12328,offset=j*12328*8)
            need(k not in source or np.array_equal(source[k],value),'Duplicate control')
            source[k]=value
    panel={};cols={};orig={};meta=collections.defaultdict(list)
    perm=np.argsort(np.asarray(C,dtype='int64'))
    for f in S['files']:
        if f['panel']=='TR':continue
        url=f['url'];batch=batches[url]
        keys=f['profiles'];tag=f['panel']
        sym,h,arr=parse(checked('exports/'+url.rsplit('/',1)[1],f['sha256']),f['sha256'])
        need(sym==[sy[k] for k in C],'Control labels')
        for u in keys:
            need(u in h and u not in cols,'Selection')
            x=arr[:,h.index(u)]
            cols[u]=(tag,batch)
            meta[tag,batch].append([url,u,u in ci,u in source])
            if u not in source:continue
            need(u in ci and np.max(np.abs(x-source[u][perm]))<=1e-5,'Control values')
            orig[u]=x
            if tag=='MF':panel.setdefault(batch,[]).append(u)
    need(len(meta)>0 and len(cols)==334 and len(orig)==302 and len(panel)==11,'Profile numbers')
    denominators=[]
    for (tag,batch),v in sorted(meta.items()):
        denominators.append([tag,batch,len(set(q[0]for q in v)),len(v),sum(q[3] for q in v),
                            sum(q[2] and not q[3] for q in v),sum(not q[2] for q in v)])
    bs=sorted(panel)
    A=[];E=[]
    for batch in bs:
        profiles=sorted(panel[batch])
        A.append(np.column_stack([source[u]for u in profiles]).mean(1))
        E.append(np.column_stack([orig[u]for u in profiles]).mean(1))
    A=np.stack(A);E=np.stack(E)
    # Check assignment equivalence and whether the two ambiguous rows are always maxima.
    need(abs(A[:,perm]-E).max()<=1.e-12,'Mean assignment')
    anchor=[]
    ia,ib=C.index('2597'),C.index('57415')
    for u in sorted(panel['XPR008_MCF7.311_96H']):
        v=source[u]
        anchor.append([u,float(v[ia]),float(v[ib]),float(v.max()),int(v[ia]==v[ib]),int(v[ia]==v.max()),int((v==v[ia]).sum())])
    need(len(anchor)==24,'Ambiguity panel')
    idx={k:j for j,k in enumerate(C)};sel=np.array([idx[g] for g in T[:1000]])
    landmarks=np.array([i for i,g in enumerate(T[:1000]) if feat[g]=='landmark'])
    need(len(landmarks)==197,'Measured rows')
    names=[];targets=[];which=[];keylabels=[]
    for f in sorted(S['block_files'],key=lambda t:t['url']):
        u=f['url']
        sym,h,X=parse(checked('exports/'+u.rsplit('/',1)[1],f['sha256']),f['sha256'])
        need(sym==[sy[k]for k in T] and h==f['profiles'],'Target labels and header')
        z=f['batch'];which.append(bs.index(z))
        targets.append(X[:1000].mean(1));names.append(u.rsplit('/',1)[-1][:-7])
        keylabels.append([z,f['perturbation'],h[0].rsplit(':',1)[1]])
    need(len(names)==len(set(names))==27,'Panel count')
    which=np.array(which);targets=np.stack(targets)
    # Explicitly index by textual ID before stable sorting. Equality preserves the ID tie rule.
    datasets=[('block',np.arange(1000),100),('block_landmarks',landmarks,20)]
    def select(X,n,k):
        rank=np.argsort(-np.abs(X[:,n]),axis=1,kind='stable')
        out=np.zeros(rank.shape,dtype=bool)
        np.put_along_axis(out,rank[:,:k],True,axis=1)
        return out
    def verify(X,J,k,M):
        for j,g in enumerate(X):
            oracle=sorted(range(len(J)),key=lambda i:(-abs(g[J[i]]),T[J[i]]))
            need(set(oracle[:k])==set(np.flatnonzero(M[j])),'List comparison')
    fixed=targets-A[which][:,sel]
    seen=targets-E[which][:,sel]
    baseline={tuple(z[:5]):z for z in get('comparator_results.json')['contrast'] if z[3]=='all' and z[8] in (20,100)}
    params=[];runs=[];recs=[];con=[]
    for tag,n,k in datasets:
        J=n[np.argsort(np.asarray(T)[n])]
        F=select(fixed,J,k);G=select(seen,J,k)
        verify(fixed,J,k,F);verify(seen,J,k,G)
        expected=(F&G).sum(axis=1)
        for w,(base,(b,name,well)) in enumerate(zip(names,keylabels)):
            key=(base,b,name,'all',tag)
            need(baseline[key][11]==int(expected[w]),'Match prior overlap')
        params.append((tag,J,k,F,expected))
    rg=np.random.Generator(np.random.PCG64(20261218))
    mat=np.empty((2,1000,27),dtype='int16')
    for j in range(1000):
        ip=rg.permutation(12328)
        rand=targets-A[:,ip[sel]][which]
        for x,(tag,J,k,F,observed) in enumerate(params):
            v=select(rand,J,k)
            if j in (0,499,999):verify(rand,J,k,v)
            mat[x,j]=(F&v).sum(axis=1)
    def summary(tag,n,obs,values):
        qs=np.percentile(values,[2.5,50,97.5],method='linear')
        return [tag,n,obs,*qs,int((values<obs).sum()),int((values==obs).sum()),int((values>obs).sum())]
    for x,(tag,J,k,F,observed) in enumerate(params):
        W=mat[x];meds=[]
        for j in range(len(names)):
            recs.append([*keylabels[j],*summary(tag,k,int(observed[j]),W[:,j])])
        for r in range(len(bs)):meds.append(np.median(W[:,which==r],axis=1))
        val=np.median(W,axis=1);bm=np.median(np.stack(meds),axis=0)
        obs1=float(np.median(observed));obs2=float(np.median([np.median(observed[which==r])for r in range(len(bs))]))
        con.append(['file_median',*summary(tag,k,obs1,val)])
        con.append(['batch_median',*summary(tag,k,obs2,bm)])
        for j in range(1000):runs.append([tag,j+1,val[j],bm[j],*W[j].tolist()])
    def table(name,keys,items):
        with (dest/(name+'.csv')).open('x',encoding='utf-8',newline='') as fp:
            w=csv.writer(fp,lineterminator='\n');w.writerow(keys.split());w.writerows(items)
    table('control_batches','panel batch files selected included no_vector no_source_id',denominators)
    table('anchor_values','profile GAPDH C3orf14 maximum equal at_maximum multiplicity',anchor)
    head='features k observed q025 median q975 less equal greater'
    table('panel_reference','summary '+head,con)
    table('panel_files','batch target well '+head,recs)
    table('panel_draws','features draw file_median batch_median '+' '.join(['well_%02d'%(j+1)for j in range(27)]),runs)
    res=dict(script=sha(Path(__file__).read_bytes()),selected_batches=len(set(v[1] for v in denominators)),tested_batches=len(set(v[1]for v in denominators if v[4])),
          full_batches=sum(v[3]==v[4] for v in denominators),assay_columns=len(orig),draws=1000,seed=20261218,numpy=np.__version__,python=sys.version.split()[0],files={f.name:sha(f.read_bytes())for f in dest.glob('*.csv')})
    write(dest/'panel_checks.json',res)
    print('Batches, tested',res['selected_batches'],res['tested_batches'])
    print('Anchor diagnostics',sum(g[4]for g in anchor),sum(g[5]for g in anchor),len(set(g[1]for g in anchor)),min(g[1]for g in anchor),max(g[1]for g in anchor))
    print('Panel reference',con)
if __name__=='__main__':
    a=argparse.ArgumentParser(description=__doc__)
    a.add_argument('--input',required=True,type=Path);a.add_argument('--out',required=True,type=Path)
    p=a.parse_args();src=p.input.resolve();dest=p.out.resolve()
    need(dest!=src and not dest.is_relative_to(src) and not dest.is_relative_to(BASE/'inputs'),'Fresh output required')
    main(*fetcher(src),dest)
