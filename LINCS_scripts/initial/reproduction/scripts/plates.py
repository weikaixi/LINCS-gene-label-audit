"""Sensitivity to plate, export grouping and single construct in public MCF7 samples."""
from pathlib import Path
import sys,hashlib,io,zlib,csv,json,argparse,collections
import numpy as np
import h5py
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE))
from verify_sources import S,AUX,BASE,get,fetcher,need,sha,RangeFile
from control_math import parse,write,gene_map,extremes,symbol_matrix
from functional_checks import rho,top
from calibrate_v2 import uncompressed
K='XPR010_MCF7.311_96H'
def main(checked,read_at,dest):
    dest.mkdir(exist_ok=False,parents=True)
    ant=checked('auxiliary/geneinfo_beta.txt',AUX['geneinfo_beta.txt'])
    sy=gene_map(ant)
    data=get('source_units.json')
    units=data['plates']
    plant={u[1]:u for u in units}
    rna=lambda u:plant[u][2]
    coord=lambda u:plant[u][3]
    need(len(plant)==len({(p[2],p[3])for p in units})==375,'Unique profile and RNA well')
    ids={u for u in plant if plant[u][0]=='MF'and plant[u][7]}
    def axis(k):
        stream=RangeFile(S[k]['bytes'],[(a,read_at(k,a,b,d))for a,b,d in S['metadata_'+k]])
        with h5py.File(stream,'r')as h:
            r=uncompressed(h,stream);idx={v.decode():j for j,v in enumerate(h['0/META/COL/id'][:])}
        return r,idx
    C,ci=axis('control');T,ti=axis('target')
    need(len(set(C))==12328 and set(C)==set(T),'Axis')
    ci1={g:i for i,g in enumerate(C)}
    gather=np.array([ci1[g] for g in T])
    source={};disp={};target={};tpanel={};plate_ctrl=collections.defaultdict(list)
    for lo,hi,d,ps in S['ranges']:
        if not set(ps)&ids:continue
        data1=read_at('control',lo,hi,d)
        for j,k in enumerate(ps):
            if k not in ids:continue
            need(lo+j*12328*8==6003+ci[k]*12328*8,'Offset')
            value=np.frombuffer(data1,dtype='<f8',count=12328,offset=j*12328*8)
            need(k not in source or np.array_equal(source[k],value[gather]),'Repeat')
            source[k]=value[gather]
    need(set(source)==ids,'Complete MF controls')
    for f in S['files']+S['block_files']:
        if f['panel'] in ('CG','NB'):continue
        url=f['url'];batch='_'.join(f['profiles'][0].split('_')[:3])
        sym,h,arr=parse(checked('exports/'+url.rsplit('/',1)[1],f['sha256']),f['sha256'])
        is_c=f['panel']=='MF';axis0=C if is_c else T
        need(sym==[sy[k]for k in axis0] and set(h)==set(f['profiles']),'Labels and profiles')
        for u in h:
            need(rna(u).startswith(batch+'_') and coord(u)==u.split(':')[-1],'Metadata mismatch')
            x=arr[:,h.index(u)]
            if is_c:
                if u not in source:continue
                disp[u]=x[gather];plate_ctrl[rna(u)].append(u)
            elif f['panel']=='TR':target[u]=x
            else:tpanel[u]=x[:1000]
    need([len(x) for x in [disp,plate_ctrl,target,tpanel]]==[261,31,6,82],'Roster')
    need(set(get('control_results.json')['ctr'])=={u for u in ids if rna(u).startswith(K+'_')},'XPR010 controls')
    pts=sorted({rna(u)for u in target})
    ctrl=sorted(u for u in ids if rna(u)in pts)
    common=set.intersection(*[{coord(u)for u in plate_ctrl[l]}for l in pts])
    constructs={coord(u):{plant[v][4]for v in target if coord(v)==coord(u)}for u in target}
    need(len(pts)==3 and len(ctrl)==26 and len(common)==8 and len(constructs)==2 and all(len(q)==1 for q in constructs.values()),'XPR010 design')
    summaries=[];ranks=[];absolute=[]
    def grp(values,mode):
        if mode=='mean':return [sorted(u for u in values if rna(u)==p)for p in pts]
        return [[u]for u in sorted(values)]
    def comp(k,ut,uc,mode='cols'):
        tg=grp(ut,mode);cg=grp(uc,mode)
        def means(X,q):
            return symbol_matrix(T,sy,[np.stack([X[u]for u in l],axis=1).mean(1)for l in q])
        names,t=means(target,tg)
        _,a=means(disp,cg);_,b=means(source,cg)
        t,a,b=[np.round(x,10)for x in [t,a,b]]
        def scores(x):
            with np.errstate(divide='ignore',invalid='ignore'):
                return (np.log2(t.mean(1)/(x.mean(1)+.001)+.001),
                    (t.mean(1)-x.mean(1))/np.sqrt(t.var(1,ddof=1)/t.shape[1]+x.var(1,ddof=1)/x.shape[1]))
        for metric,d,e in zip(('ratio','Welch'),scores(a),scores(b)):
            nbad=int((~np.isfinite(d)|~np.isfinite(e)).sum())
            row=[k,metric,len(ut),len(uc),len(tg),len(cg),len(names),nbad]
            if nbad:ranks.append(row+[None]*6);continue
            U,P=extremes(d,100,names);V,Q=extremes(e,100,names)
            r=[len(v&w)for v,w in zip(U,V)]
            r0=len(U[0]&V[1])+len(U[1]&V[0])
            need(r[2]==sum(r[:2])+r0,'Tail accounting')
            ranks.append(row+[*r,r0,rho(d,e),max(q[0]for q in P+Q)])
    comp('original',list(target),ctrl)
    comp('equal_plates',list(target),ctrl,'mean')
    comp('eight_common_positions',list(target),[u for u in ctrl if coord(u)in common])
    for c in sorted(constructs):
        comp('construct_'+c,[u for u in target if coord(u)==c],ctrl)
    for p in pts:
        k=p[len(K)+1:]
        comp('only_'+k,[u for u in target if rna(u)==p],[u for u in ctrl if rna(u)==p])
        comp('omit_'+k,[u for u in target if rna(u)!=p],[u for u in ctrl if rna(u)!=p])
    for f in sorted(S['block_files'],key=lambda x:x['url']):
        pl=sorted({rna(u)for u in f['profiles']})
        use=[k for k in pl if k in plate_ctrl]
        count=sum(rna(u)in use for u in f['profiles'])
        nu=sum(len(plate_ctrl[k])for k in use)
        summaries.append([f['batch'],f['perturbation'],coord(f['profiles'][0]),len(f['profiles']),count,nu,len(pl),len(use),','.join(x for x in pl if x not in use) or 'none'])
        if not use:
            absolute.append(summaries[-1][:3]+[None]*5);continue
        def contrasts(Control):
            d=[]
            for pt in use:
                a=np.stack([tpanel[u] for u in f['profiles'] if rna(u)==pt],axis=1).mean(1)
                b=np.stack([Control[u][:1000] for u in sorted(plate_ctrl[pt])],axis=1).mean(1)
                d.append(a-b)
            return np.stack(d,axis=1).mean(1)
        a,b=contrasts(disp),contrasts(source)
        lab=np.array(T[:1000])
        x,j=top(a,100,lab);y,h=top(b,100,lab)
        absolute.append(summaries[-1][:3]+[len(x&y),rho(a,b),int((np.sign(a)!=np.sign(b)).sum()),j,h])
    def table(name,keys,items):
        with (dest/(name+'.csv')).open('x',encoding='utf-8',newline='') as fp:
            w=csv.writer(fp,lineterminator='\n');w.writerow(keys.split())
            for row in items:w.writerow(['NA' if v is None else v for v in row])
    table('rna_records','panel profile rna_plate coordinate construct qc_pass plate_in_frame eligible',units)
    table('target_origin','target prior_panel',data['targets'])
    table('paired_scope','batch target position selected used controls selected_plates used_plates missing_plates',summaries)
    table('paired_effect','batch target position overlap rho sign_changes displayed_tie aligned_tie',absolute)
    table('plate_scores','design method targets controls target_units control_units genes undefined upper lower shared switched rho largest_tie',ranks)
    out=[z[3]for z in absolute if z[3]is not None]
    res=dict(script=sha(Path(__file__).read_bytes()),manifest=sha((BASE/'inputs/source_units.json').read_bytes()),numpy=np.__version__,python=sys.version.split()[0],files={f.name:sha(f.read_bytes())for f in dest.glob('*.csv')},excluded=sum(r[3]-r[4]for r in summaries),files_used=len(out),center=float(np.median(out)),limits=[min(out),max(out)])
    write(dest/'plate_checks.json',res)
    print(res['excluded'],res['files_used'],res['center'],res['limits'])
    print('Score overlap',[(q[0],q[1],q[10])for q in ranks])
if __name__=='__main__':
    a=argparse.ArgumentParser(description=__doc__)
    a.add_argument('--input',required=True,type=Path);a.add_argument('--out',required=True,type=Path)
    p=a.parse_args();src=p.input.resolve();dest=p.out.resolve()
    need(dest!=src and not dest.is_relative_to(src) and not dest.is_relative_to(BASE/'inputs'),'Fresh output required')
    main(*fetcher(src),dest)
