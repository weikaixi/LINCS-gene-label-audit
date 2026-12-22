"""Independent implementation and retrospective sensitivity to control batch."""
from pathlib import Path
import sys,hashlib,io,zlib,csv,json,argparse
import numpy as np
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE))
from identify import infer,transfer,test
from verify_sources import S,BASE,get,fetcher,need,sha,RangeFile
from control_math import parse,write
from calibrate_v2 import uncompressed
import h5py

import scipy
from scipy.spatial import cKDTree

def index_tree(x,y,t):
    # Search all neighbors at absolute Chebyshev distance t, then remove any
    # candidates admitted by a one-step conservative floating-point margin.
    nearby=cKDTree(x).query_ball_point(y,r=np.nextafter(t,np.inf),p=np.inf,eps=0)
    pairs=[(i,j) for i,grp in enumerate(nearby) for j in grp if np.max(np.abs(y[i]-x[j]))<=t]
    a=np.bincount([r for r,c in pairs],minlength=len(x))
    b=np.bincount([c for r,c in pairs],minlength=len(x))
    m=np.full(len(x),-1,dtype='int64')
    for i,j in pairs:
        if a[i]==b[j]==1:m[i]=j
    return m,nearby
def main(checked,read_at,dest):
    dest.mkdir(exist_ok=False,parents=True)
    test()
    def axis(k):
        blocks=[(i,read_at(k,i,j,h)) for i,j,h in S['metadata_'+k]]
        s=RangeFile(S[k]['bytes'],blocks)
        with h5py.File(s,'r') as h:
            r=uncompressed(h,s)
            c={q.decode():i for i,q in enumerate(h['0/META/COL/id'][:])}
        return r,c
    rid,cid=axis('control')
    kt,kid=axis('target')
    measured={x[0] for x in get('control_results.json')['profiles'] if x[4] is not None}
    def block(n,raw,key):
        A={u:np.full(n,np.nan) for u in key}
        for i,j,l,h,d in S[raw]:
            data=read_at('target',l,h,d)
            x=np.frombuffer(zlib.decompress(data),dtype='<f4').reshape((262,1000))
            for u in key:
                if i<=kid[u]<i+262:
                    size=min(n-j,1000);A[u][j:j+size]=x[kid[u]-i,:size]
        need(all(np.isfinite(v).all() for v in A.values()),'Knockout reference coverage')
        return A
    R={}
    for lo,hi,d,ps in S['ranges']:
        data=read_at('control',lo,hi,d)
        for i,k in enumerate(ps):
            need(lo+i*12328*8==6003+cid[k]*12328*8,'Offset')
            if k in measured:R[k]=np.frombuffer(data,dtype='<f8',count=12328,offset=i*12328*8)
    need(set(R)==measured and len(R)==302,'Control coverage')
    tr=[z for z in S['files'] if z['panel']=='TR']
    tg=block(12328,'target_ranges',[u for f in tr for u in f['profiles']])
    panel=block(1000,'block_ranges',S['block_index'])
    def aligned(files,source,n,group):
        rows={}
        for f in files:
            raw=checked('exports/'+f['url'].rsplit('/',1)[1],f['sha256'])
            labels,p,x=parse(raw,f['sha256'])
            for k in f['profiles']:
                if k not in source:continue
                need(k not in rows,'Duplicate selected column')
                rows[k]=(f['url'],x[:n,p.index(k)])
        need(set(rows)==set(source),'Profile sets')
        names=sorted(rows,key=lambda k:(rows[k][0],k))
        fit=[k for k in names if group(k)];held=[k for k in names if not group(k)]
        need(set(rows[k][0] for k in fit).isdisjoint(rows[k][0] for k in held),'File overlap')
        X=np.stack([source[k] for k in fit+held],axis=1)
        Y=np.stack([rows[k][1] for k in fit+held],axis=1)
        return X,Y,fit,held
    A=aligned([z for z in S['files'] if z['panel']!='TR'],R,12328,lambda k:k.startswith('XPR008_MCF7.311_96H_'))
    B=aligned(tr,tg,12328,lambda k:k.endswith(':F08'))
    C=aligned(S['block_files'],panel,1000,lambda k:k.startswith('XPR008_MCF7.311_96H_'))
    need([(len(x[2]),len(x[3])) for x in (A,B,C)]==[(24,278),(3,3),(12,70)],'Splits')

    aux=checked('auxiliary/geneinfo_beta.txt',get('lincs_records.json')['meta']['geneinfo_sha256'])
    ann={g['gene_id']:g for g in csv.DictReader(io.StringIO(aux.decode('utf-8-sig')),delimiter='\t')}
    summary=[];dispute=[]
    def use(data,group,mask,axis,exp,tol,report=False):
        X,Y,fit,held=data
        idx=[j for j,k in enumerate(fit+held) if mask(k)]
        rest=[j for j,k in enumerate(fit+held) if not mask(k)]
        hit,near=index_tree(X[:,idx],Y[:,idx],tol)
        chk,c=infer(X[:,idx],Y[:,idx],tol)
        need(np.array_equal(hit,chk),'Tree result differs at '+group)
        m=np.flatnonzero(hit>=0);un=np.flatnonzero(hit<0)
        er=np.abs(X[np.ix_(hit[m],rest)]-Y[np.ix_(m,rest)])
        summary.append([group,len(X),len(idx),len(rest),len(m),len(un),int(np.sum(hit[m]!=exp[m])),
                        int(er.size),int(np.sum(er>tol)) if rest else None,float(er.max()) if rest else None,
                        sha((''.join(str(i)+'\n' for i in hit)).encode())])
        if report:
            for j in un:
                for q in sorted(near[j]):
                    if np.max(np.abs(Y[j,idx]-X[q,idx]))>tol:continue
                    delta=np.abs(Y[j,rest]-X[q,rest])
                    dispute.append([group,int(j),int(q),axis[q],ann[axis[q]]['gene_symbol'],ann[axis[q]]['feature_space'],int(q==exp[j]),len(rest),int(np.sum(delta>tol)),float(np.max(delta))])
        print(group,summary[-1][2:10],flush=True)
    order=np.argsort(np.asarray(rid,dtype='int64'))
    batches=sorted({z['batch'] for z in S['block_files']})
    need(len(batches)==11,'Batch count')
    for b in batches:use(A,b,lambda k:k.startswith(b+'_'),rid,order,1e-5,b.startswith('XPR008_'))
    use(A,'all_controls',lambda k:True,rid,order,1e-5)
    use(B,'F08',lambda k:k.endswith(':F08'),kt,np.arange(len(kt)),1e-6,True)
    use(C,'block',lambda k:k.startswith('XPR008_MCF7.311_96H_'),kt[:1000],np.arange(1000),1e-6)
    def table(name,keys,items):
        with (dest/(name+'.csv')).open('x',encoding='utf-8',newline='') as fp:
            w=csv.writer(fp,lineterminator='\n');w.writerow(keys.split())
            for row in items:w.writerow(['NA' if v is None else v for v in row])
    table('batches','dataset rows anchors held_profiles mutual unresolved other_index tested_values above_tolerance max_abs index_sha256',summary)
    table('ambiguous','dataset export_index reference_index gene_id gene_symbol feature_class predicted_by_order held_profiles above_tolerance max_abs',dispute)
    write(dest/'batch_checks.json',dict(csv_sha256={f.name:sha(f.read_bytes()) for f in dest.glob('*.csv')},numpy=np.__version__,python=sys.version.split()[0],scipy=scipy.__version__,source_type='same archived matched public file bytes',design='identification_sensitivity.md',code={p.name:sha(p.read_bytes()) for p in (HERE/'identify.py',Path(__file__))}))
if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__);ap.add_argument('--input',required=True,type=Path);ap.add_argument('--out',required=True,type=Path)
    opt=ap.parse_args();src=opt.input.resolve();dest=opt.out.resolve()
    need(dest!=src and not dest.is_relative_to(src) and not dest.is_relative_to(BASE/'inputs'),'Fresh output required')
    main(*fetcher(src),dest)
