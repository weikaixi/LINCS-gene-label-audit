"""Retrospective coverage and equal-weight sensitivity using previously stored public matrix blocks.

No downloads and no source table edits. Keep the 82-panel inclusion roster explicit.
"""
from pathlib import Path
import sys,hashlib,io,zlib,csv,json,argparse
import numpy as np
from scipy.stats import spearmanr,ttest_ind
import h5py,scipy
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE))
from verify_sources import S,AUX,BASE,get,fetcher,need,sha,RangeFile
from control_math import parse,write,gene_map,extremes,symbol_matrix
from calibrate_v2 import uncompressed
from functional_checks import rho,top

def inventory():
    return [[f'ranges/target/{lo:012d}_{hi:012d}.bin',d,S['target']['url'],lo,hi,i,j] for i,j,lo,hi,d in get('additional_blocks.json')]
def main(checked,read_at,dest):
    dest.mkdir(exist_ok=False,parents=True)
    ant=checked('auxiliary/geneinfo_beta.txt',AUX['geneinfo_beta.txt'])
    sy=gene_map(ant)
    feat={r['gene_id']:r['feature_space'] for r in csv.DictReader(io.StringIO(ant.decode('utf-8-sig')),delimiter='\t')}
    chunks=sorted(set(tuple(z) for z in S['block_ranges']+S['target_ranges']+get('additional_blocks.json')))
    need(len(chunks)==len(set(tuple(t[:2]) for t in chunks)),'Duplicate chunk mismatch')
    def axis(k):
        pieces=[(i,read_at(k,i,j,h)) for i,j,h in S['metadata_'+k]]
        s=RangeFile(S[k]['bytes'],pieces)
        with h5py.File(s,'r') as h:
            r=uncompressed(h,s)
            d=h['0/META/COL/id']
            c={q.decode():i for i,q in enumerate(d[:])}
            need(len(c)==len(d),'Profile ID')
            if k=='target':
                mat=h['0/DATA/0/matrix']
                need(mat.chunks==(262,1000) and mat.dtype==np.dtype('<f4'),'Source layout')
                for i,j,lo,hi,digest in chunks:
                    info=mat.id.get_chunk_info_by_coord((i,j))
                    need(info.filter_mask==0 and info.byte_offset==lo and info.size==hi-lo+1,'Target location')
        return r,c
    rid,cid=axis('control')
    kt,kid=axis('target')
    need(set(rid)==set(kt) and len(kt)==len(set(kt))==12328 and len(rid)==12328,'Axes')
    sr={k:j for j,k in enumerate(rid)}
    cindex=np.array([sr[k] for k in kt])
    panel=S['block_index']
    need(all(kid[u]==z for u,z in panel.items()),'Paired offsets')
    batches={}
    for i,j,lo,hi,d in chunks:batches.setdefault(i,set()).add(j)
    symbols=[sy[g] for g in kt]
    complete={i for i,f in batches.items() if f==set(range(0,12328,1000))}
    primary=[f for f in S['files'] if f['panel']=='TR']
    original={u for f in primary for u in f['profiles']}
    selected={u for u in panel if kid[u]//262*262 in complete}
    need(len(complete)==4 and len(original)==6 and len(selected)==5 and not original&set(panel),'Coverage from stored chunks')
    target={u:np.full(12328,np.nan) for u in selected|original}
    for i,j,lo,hi,d in chunks:
        keys=[u for u in target if i<=kid[u]<i+262]
        if not keys:continue
        z=np.frombuffer(zlib.decompress(read_at('target',lo,hi,d)),dtype='<f4').reshape((262,1000))
        n=min(1000,12328-j)
        for u in keys:target[u][j:j+n]=z[kid[u]-i,:n]
    need(all(np.isfinite(v).all() for v in target.values()),'Target coverage')
    def file(f):return parse(checked('exports/'+f['url'].rsplit('/',1)[1],f['sha256']),f['sha256'])
    profile_rows=[];groups={};ko={};control_batches=set();n_by_well={}
    for f in S['block_files']+primary:
        sx,cols,x=file(f)
        need(sx==symbols and cols==f['profiles'],'Target labels or headers')
        for j,u in enumerate(cols):
            k=kid[u]//262*262
            well=u.rsplit(':',1)[1];b='_'.join(u.split('_')[:3])
            name=f['perturbation'] if u in panel else 'NR1I2'
            key=(b,name,well)
            n_by_well[key]=len(cols)
            err=None
            if u in target:
                need(u not in ko,'Target repeated')
                err=float(np.abs(x[:,j]-target[u]).max())
                need(err<=1.e-6,'Target mismatch')
                ko[u]=x[:,j]
                control_batches.add(b)
                groups.setdefault(key,[]).append(u)
            profile_rows.append(['panel' if u in panel else 'NR1I2',b,name,well,u,kid[u],k,len(batches[k]),12328 if u in target else 1000,err])
    need(len(profile_rows)==88 and set(ko)==selected|original,'Full roster')
    untreated={};wellinfo={};r={}
    for a,b,d,ids in S['ranges']:
        data=read_at('control',a,b,d)
        for j,u in enumerate(ids):
            need(6003+cid[u]*12328*8==a+j*12328*8,'Control index')
            if '_'.join(u.split('_')[:3]) in control_batches:r[u]=np.frombuffer(data,dtype='<f8',count=12328,offset=j*12328*8)
    for f in S['files']:
        if f['panel']!='MF' or not any('_'.join(u.split('_')[:3]) in control_batches for u in f['profiles']):continue
        sx,cols,x=file(f)
        need(sx==[sy[g] for g in rid],'Control labels')
        for u in f['profiles']:
            if u not in r:continue
            b='_'.join(u.split('_')[:3]);well=u.rsplit(':',1)[1]
            need(u not in untreated and b in control_batches,'Control duplication')
            y=x[:,cols.index(u)]
            need(np.abs(y-r[u][np.argsort(np.asarray(rid,dtype='int64'))]).max()<=1.e-5,'Control order')
            untreated[u]=y
            wellinfo.setdefault(b,{}).setdefault(well,[]).append(u)
    need(sorted(len(y) for y in groups.values())==[1,2,2,3,3] and len(untreated)==49,'Counts')
    ids=np.asarray(kt)
    a=np.arange(12328)
    lm=np.array([j for j,k in enumerate(kt) if feat[k]=='landmark'])
    sub={'first':a[:1000],'remainder':a[1000:],'all':a,
         'landmark_first':lm[lm<1000],'landmark_remainder':lm[lm>=1000],'landmark_all':lm}
    need([len(x) for x in sub.values()]==[1000,11328,12328,197,781,978],'Feature partitions')
    measures=[];overlap=[]
    def column(A,U):
        return np.column_stack([np.mean(np.stack([A[i]for i in g],axis=1),axis=1) for g in U])
    def descend(g,k,ids):
        return set(sorted(range(len(g)),key=lambda j:(-abs(g[j]),ids[j]))[:k])
    def compare(b,name,well,ug,v,agg):
        wells=wellinfo[b]
        use=[sorted(wells[k])for k in sorted(wells)]
        if agg=='per_profile':use=[[u]for group in use for u in group]
        T=column(ko,ug)
        C=column(untreated,use)[cindex]
        D=column(r,use)[cindex]
        for tag,i in sub.items():
            n=len(i);k=20 if tag.startswith('landmark') else 100
            x=T[i].mean(1)-C[i].mean(1);y=T[i].mean(1)-D[i].mean(1)
            g,h=top(x,k,ids[i]);m,w=top(y,k,ids[i])
            corr=rho(x,y)
            need(descend(x,k,ids[i])==g and descend(y,k,ids[i])==m,'Alternate sort')
            need(abs(float(spearmanr(x,y).statistic)-corr)<1e-12,'Correlation')
            measures.append([b,name,well,agg,sum(map(len,ug)),v,len(ug),sum(map(len,use)),len(use),tag,n,k,len(g&m),k*k/n,corr,int(np.sum(np.sign(x)!=np.sign(y))),h,w])
        if name!='NR1I2' or agg!='per_well':return
        syms,T1=symbol_matrix(kt,sy,list(T.T))
        C1=symbol_matrix(kt,sy,list(C.T))[1]
        D1=symbol_matrix(kt,sy,list(D.T))[1]
        for prec in ['native','canonical']:
            t,c,d=[u if prec=='native' else np.round(u,10)for u in (T1,C1,D1)]
            def scores(a,b):
                q=a.mean(1);v=b.mean(1)
                with np.errstate(divide='ignore',invalid='ignore'):
                    ratio=np.log2(q/(v+.001)+.001)
                    welch=(q-v)/np.sqrt(a.var(1,ddof=1)/a.shape[1]+b.var(1,ddof=1)/b.shape[1])
                z=ttest_ind(a,b,axis=1,equal_var=False).statistic
                need(np.allclose(z,welch,equal_nan=True,atol=1e-10,rtol=1e-10),'Welch formula')
                return [ratio,welch]
            for m1,x,y in zip(['ratio','welch'],scores(t,c),scores(t,d)):
                missing=int(np.sum(~np.isfinite(x)|~np.isfinite(y)))
                if missing:
                    overlap.append([prec,m1,len(t),t.shape[1],c.shape[1],missing]+[None]*6);continue
                q,o=extremes(x,100,syms);r1,p=extremes(y,100,syms)
                overlap.append([prec,m1,len(t),t.shape[1],c.shape[1],missing,len(q[2]&r1[2]),len(q[0]&r1[0]),len(q[1]&r1[1]),len(q[0]&r1[1])+len(q[1]&r1[0]),rho(x,y),max(a1[0]for a1 in o+p)])
    for key,u in sorted(groups.items()):
        b,name,well=key
        if name!='NR1I2':compare(b,name,well,[[k] for k in sorted(u)],n_by_well[key],'per_profile')
    for b,name in sorted(set((b,n) for b,n,w in groups if n in ('JAK1','NR1I2'))):
        keys=sorted(k for k in groups if k[:2]==(b,name))
        compare(b,name,','.join(k[2]for k in keys),[sorted(groups[k])for k in keys],sum(n_by_well[k] for k in keys),'per_well')
    def table(name,keys,items):
        with (dest/(name+'.csv')).open('x',encoding='utf-8',newline='') as fp:
            w=csv.writer(fp,lineterminator='\n');w.writerow(keys.split())
            for row in items:w.writerow(['NA' if v is None else v for v in row])
    table('block_inventory','path sha256 matrix start_inclusive end_inclusive profile_start gene_start',inventory())
    table('profile_scope','panel batch target well profile source_index block_start available_blocks checked_features max_full_error',profile_rows)
    table('feature_scope','batch target wells weighting included original target_units controls control_units feature_set features k overlap independent_expectation spearman sign_disagreement displayed_tie aligned_tie',measures)
    table('well_scores','precision method symbols target_wells control_wells undefined overlap upper lower switched spearman largest_cutoff_tie',overlap)
    res=dict(script=sha(Path(__file__).read_bytes()),license='derived results for author review',source='pre-existing public LINCS range cache',python=sys.version.split()[0],numpy=np.__version__,scipy=scipy.__version__,h5py=h5py.__version__,ranges=len(chunks),covered_profiles=len(selected),files={f.name:sha(f.read_bytes())for f in dest.glob('*.csv')})
    write(dest/'extra_checks.json',res)
    print('Additional source check complete. Full-gene panel sensitivity profiles',len(selected),'profiles covered in total',len(ko))
if __name__=='__main__':
    a=argparse.ArgumentParser(description=__doc__)
    a.add_argument('--input',required=True,type=Path);a.add_argument('--out',required=True,type=Path)
    p=a.parse_args();src=p.input.resolve();dest=p.out.resolve()
    need(dest!=src and not dest.is_relative_to(src) and not dest.is_relative_to(BASE/'inputs'),'Fresh output required')
    main(*fetcher(src),dest)
