"""Reproduce the value-only identification experiment and its held-out diagnostics."""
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
    stats=[];detail=[];fits=[];assignments={}
    def run(label,data,n,tol,cases):
        X,Y,fit,hold=data
        for i,k in enumerate(fit):fits.append([label,i+1,k])
        for a in n:
            hit,c=infer(X[:,:a],Y[:,:a],tol)
            ix=np.flatnonzero(hit>=0)
            expected=cases()
            neq=int((hit[ix]!=expected[ix]).sum())
            err=transfer(X[:,len(fit):],Y[:,len(fit):],hit,tol)
            fail=sum(e[0] for e in err if e is not None) if len(ix) else None
            worst=max(e[1] for e in err) if len(ix) else None
            same=sum(e[0]==0 for e in err if e is not None) if len(ix) else None
            digest=sha((''.join(str(i)+'\n' for i in hit)).encode())
            stats.append([label,a,len(X),tol,c['unique'],c['multiple'],c['competing'],c['no_candidate'],neq,
                           len(hold),len(ix)*len(hold),fail,same,worst,digest])
            for k,v in zip(hold,err):detail.append([label,a,k,len(ix),*(v or [None,None])])
            if a==n[-1] and not label.startswith('sim'):assignments[label]=hit.tolist()
    run('control',A,[1,2,3,6,12,24],1e-5,lambda:np.argsort(np.asarray(rid,dtype='int64')))
    run('NR1I2',B,[3],1e-6,lambda:np.arange(12328))
    run('block',C,[12],1e-6,lambda:np.arange(1000))
    X,Y,fit,hold=A
    permutation=np.random.Generator(np.random.PCG64(12082026)).permutation(len(X))
    artificial=X[permutation].copy()
    run('sim_common',(X,artificial,fit,hold),[24],1e-5,lambda:permutation)
    drift=artificial.copy();drift[:,24:]=np.roll(artificial[:,24:],1,axis=0)
    run('sim_changed',(X,drift,fit,hold),[24],1e-5,lambda:permutation)
    swap=artificial.copy();swap[:,[0,1]]=swap[:,[1,0]]
    run('sim_bad_pair',(X,swap,fit,hold),[24],1e-5,lambda:permutation)
    def table(name,keys,rows):
        with (dest/(name+'.csv')).open('x',encoding='utf-8',newline='') as fp:
            w=csv.writer(fp,lineterminator='\n');w.writerow(keys.split())
            for row in rows:w.writerow(['NA' if v is None else v for v in row])
    table('identification','dataset anchors rows tolerance mutual multiple competing missing other_index held_profiles tested_values above_tolerance profiles_passing max_abs index_sha256',stats)
    table('transfer','dataset anchors profile mapped_rows above_tolerance max_abs',detail)
    table('anchors','dataset position profile',fits)
    table('positions','zero_based_export control_source NR1I2_source block_source',
          [[j,assignments['control'][j],assignments['NR1I2'][j],assignments['block'][j] if j<1000 else None] for j in range(len(rid))])
    print('Checks for mapped rows only. Rows with no unique mapping excluded from holdout residuals.')
    for row in stats:print(*row[:-1])
    write(dest/'identification_checks.json',dict(csv_sha256={f.name:sha(f.read_bytes()) for f in dest.glob('*.csv')},numpy=np.__version__,python=sys.version.split()[0],source_type='same archived matched public file bytes',design='identification_plan.md',code={p.name:sha(p.read_bytes()) for p in (HERE/'identify.py',Path(__file__))}))
if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__);ap.add_argument('--input',required=True,type=Path);ap.add_argument('--out',required=True,type=Path)
    opt=ap.parse_args();src=opt.input.resolve();dest=opt.out.resolve()
    need(dest!=src and not dest.is_relative_to(src) and not dest.is_relative_to(BASE/'inputs'),'Fresh output required')
    main(*fetcher(src),dest)
