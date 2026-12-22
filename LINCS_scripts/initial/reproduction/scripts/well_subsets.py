"""All nonempty within-batch subsets of intact target and control wells.

Reconstruct the numerical inputs by matching the earlier six and 26 public profile IDs.
Read HTML and plain text separately. Keep every observed cell of each implemented score.
"""
from pathlib import Path
import sys,math,io,csv,argparse,json,re,statistics,collections,zlib
from decimal import Decimal
import numpy as np
import itertools
from scipy import stats
import scipy,h5py
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE))
from verify_sources import S,AUX,need,sha,RangeFile,get,fetcher,BASE
from control_math import StaticTable,score,parse,write
from calibrate_v2 import uncompressed
K='XPR010_MCF7.311_96H'
N='benchmarking_deg_NR1I2_L1000_CRISPR_KO_batch.ipynb'
def read_static(raw):
    need(sha(raw)==AUX[N],'Notebook digest')
    book=json.loads(raw)
    cell=book['cells'][44]
    need('batch_signatures' in ''.join(cell['source']),'Archive cell')
    out=cell['outputs']
    assert len(out)==12
    names={'FC':'published_fc_recipe','RANKSUM':'wilcoxon_ranksum','TTEST':'welch_t'}
    logs=[];printed=[]
    for j in range(0,len(out),2):
        heading=''.join(out[j]['data']['text/markdown']).strip()
        key=re.fullmatch(r'All ([A-Z-]+) batch signatures',heading).group(1)
        data=out[j+1]['data']
        parser=StaticTable();parser.feed(''.join(data['text/html']))
        tags=parser.r[0]
        need(tags.count(K)==1 and parser.r[1][0]=='Gene','Exact batch header')
        ix=tags.index(K)
        pairs=[]
        for row in parser.r[2:]:
            if row[0] in ('...','…'):continue
            need(len(row)==len(tags) and math.isfinite(float(row[ix])),'Displayed value')
            pairs.append((row[0],row[ix]))
        need(len(pairs)==len(set(g for g,d in pairs)),'Duplicate displayed cell')
        txt=''.join(data['text/plain']).splitlines()
        inds=[i for i,l in enumerate(txt)if K in l.split()]
        plain={}
        if len(inds)==1:
            i=inds[0];pos=txt[i].split().index(K)+1
            for line in txt[i+1:]:
                st=line.split()
                if not st:break
                if st[0] in ('Gene','...','…'):continue
                if st[0].startswith('XPR') or st[0].startswith('['):break
                need(st[0] not in plain and len(st)>pos,'Plain text shape')
                plain[st[0]]=st[pos]
        status=['missing' if g not in plain else 'equal' if float(plain[g])==float(d) else 'conflict' for g,d in pairs]
        logs.append([44,j+1,key,K,len(pairs),len(plain),status.count('equal'),status.count('conflict'),int(key in names)])
        if key in names:
            for (g,d),q in zip(pairs,status):printed.append((key,names[key],g,d,plain.get(g),q))
    return printed,logs
def scalar(t,c):
    a=statistics.mean(t);b=statistics.mean(c)
    return dict(published_fc_recipe=math.log2(a/(b+.001)+.001),
        welch_t=float(stats.ttest_ind(t,c,equal_var=False).statistic),
        wilcoxon_ranksum=float(stats.ranksums(t,c).statistic))
def main(checked,read_at,dest):
    dest.mkdir(exist_ok=False,parents=True)
    def aux(name):return checked('auxiliary/'+name,AUX[name])
    def rows(name):return list(csv.DictReader(io.StringIO(aux(name).decode('utf-8-sig')),delimiter='\t'))
    obs,log=read_static(aux(N))
    print('Visible records',log,flush=True)
    gene={r['gene_id']:r['gene_symbol']for r in rows('geneinfo_beta.txt')}
    def axis(k):
        stream=RangeFile(S[k]['bytes'],[(a,read_at(k,a,b,d))for a,b,d in S['metadata_'+k]])
        with h5py.File(stream,'r')as h:
            r=uncompressed(h,stream);idx={v.decode():j for j,v in enumerate(h['0/META/COL/id'][:])}
        return r,idx
    C,ci=axis('control');T,ti=axis('target')
    need(len(set(C))==12328 and set(C)==set(T),'Axis')
    yf={};xf={};files={};R={}
    for f in S['files']:
        group=[q for q in f['profiles']if q.startswith(K+'_')]
        if not group:continue
        need(f['panel'] in ('TR','MF'),'File group')
        raw=checked('exports/'+f['url'].rsplit('/',1)[1],f['sha256'])
        sy,h,arr=parse(raw,f['sha256'])
        ty=f['panel']=='TR';axis0=T if ty else C
        need(sy==[gene[i] for i in axis0] and set(h)==set(group),'Identity or additional unrecorded profile')
        files[f['url']]=ty
        for k in h:(xf if ty else yf)[k]=arr[:,h.index(k)]
    ids=sorted(yf);tg=sorted(xf)
    need(ids==sorted(get('control_results.json')['ctr'])and len(yf)==26 and len(xf)==6,'Profile identity')
    need(set(files)=={r['persistent_id']for r in rows('L1000_Controls.tsv') if r['batch']==K}|
        {r['persistent_id']for r in rows('NR1I2_L1000_CRISPRKO_data.tsv') if (r['cell_line'],r['pert_name'],r['pert_type'],r['data_level'],r['pert_time'])==('MCF7.311','NR1I2','CRISPR Knockout','3','96 h')},'Catalogue coverage')
    need(all('_'.join(k.split('_')[:3])==K for k in tg),'Target batch from full profile')
    for lo,hi,d,ps in S['ranges']:
        if not set(ps)&set(ids):continue
        data=read_at('control',lo,hi,d)
        for j,k in enumerate(ps):
            if k not in yf:continue
            need(lo+j*12328*8==6003+ci[k]*12328*8,'Offset')
            R[k]=np.frombuffer(data,dtype='<f8',count=12328,offset=j*12328*8)
    need(set(R)==set(ids),'Source controls')
    syms=sorted(set(r[2] for r in obs))
    def take(axe,data,cols):
        symbols=[gene[g]for g in axe]
        need(all(symbols.count(g)==1 for g in syms),'Displayed symbol count')
        return np.asarray([[float(data[p][symbols.index(g)])for p in cols]for g in syms])
    A=take(T,xf,tg);B=take(C,yf,ids);D=take(C,R,ids)
    def subsets(a):
        names=[b.split(':')[-1] for b in a];keys=sorted(set(names))
        for n in range(1,len(keys)+1):
            for group in itertools.combinations(keys,n):
                keep=[i for i,k in enumerate(names) if k in group]
                yield (','.join(group),keep)
    targetsets=list(subsets(tg));controlsets=list(subsets(ids))
    need(len(targetsets)==3 and len(controlsets)==511,'Groups')
    meth=['published_fc_recipe','welch_t','wilcoxon_ranksum']
    fixed={(m,g):d for label,m,g,d,p,st in obs}
    need(len(fixed)==30,'Visible fields')
    archived=np.asarray([[float(fixed[m,g]) for g in syms]for m in meth])
    tol=np.asarray([[.5*10**Decimal(fixed[m,g]).as_tuple().exponent+1e-12 for g in syms]for m in meth])
    records=[]
    for prec in ['native','canonical']:
        t,b,d=[q if prec=='native' else np.round(q,10)for q in (A,B,D)]
        for label,arr in [('displayed',b),('aligned',d)]:
            measures=[]
            for tk,tu in targetsets:
                for ck,cu in controlsets:
                    with np.errstate(divide='ignore',invalid='ignore'):
                        z=score(t[:,tu],arr[:,cu])
                    v=np.asarray([z[x] for x in meth])
                    stats0=(np.isfinite(v)&(np.abs(v-archived)<=tol)).sum(axis=1).tolist()
                    records.append([prec,label,tk,ck,len(tu),len(cu),*stats0,sum(stats0),int((~np.isfinite(v)).sum())])
                    measures.append(stats0)
            q=np.asarray(measures)
            print(prec,label,'best per method',q.max(axis=0).tolist(),'all ten hits',(q==10).sum(axis=0).tolist(),'best, count, runner up',np.max(q.sum(1)),np.sum(q.sum(1)==q.sum(1).max()),sorted(q.sum(1))[-2],'undefined',sum(r[-1] for r in records))
    with (dest/'well_subsets.csv').open('x',encoding='utf-8',newline='') as fp:
        w=csv.writer(fp,lineterminator='\n');w.writerow('precision order target_wells control_wells n_target n_control ratio welch rank_sum total undefined'.split())
        w.writerows(records)
    write(dest/'well_checks.json',dict(sha256=sha((dest/'well_subsets.csv').read_bytes()),notebook=AUX[N],script=sha(Path(__file__).read_bytes()),combinations=len(records),python=sys.version.split()[0],numpy=np.__version__,scipy=scipy.__version__))
if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__);ap.add_argument('--input',required=True,type=Path);ap.add_argument('--out',required=True,type=Path)
    opt=ap.parse_args();src=opt.input.resolve();dest=opt.out.resolve()
    need(dest!=src and not dest.is_relative_to(src) and not dest.is_relative_to(BASE/'inputs'),'Fresh output required')
    main(*fetcher(src),dest)
