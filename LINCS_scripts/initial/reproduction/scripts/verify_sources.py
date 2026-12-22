"""Portable input adapter. Does not download inputs or run the archived notebook.

Call verify_sources.py --inventory to list required input files.
See README for support for either immutable binary ranges or full matrices.
"""
from pathlib import Path
import hashlib,sys,io,math,platform,os,zipfile,zlib,csv,json,copy,argparse,re
from collections import Counter,defaultdict
HERE=Path(__file__).resolve().parent
BASE=HERE.parent
sys.path.insert(0,str(HERE))
def get(n):return json.loads((BASE/'inputs'/n).read_bytes())
def sha(b):return hashlib.sha256(b).hexdigest()
def need(x,msg):
    if not x:raise ValueError(msg)
S=get('control_sources.json')
H=get('lincs_records.json')
AUX={
'geneinfo_beta.txt':H['meta']['geneinfo_sha256'],
'L1000_Controls.tsv':'3c0e30df75abe639c1dcb4efcc83ba0781df5ce2f6e671a497f6f9a13b52312a',
'NR1I2_L1000_CRISPRKO_data.tsv':'3b1e59792ea49dcef723189cded79cb09bad3d60411df6e44a87e06012bc7747',
'benchmarking_deg_NR1I2_L1000_CRISPR_KO_batch.ipynb':'49dec18acc22a3680b09c6574a93dad99335ef7c1775036cf3d6fedf9dba731b'}
def ranges():
    for k,i,typ in [('metadata_control','control',0),('ranges','control',0),('metadata_target','target',0),('target_ranges','target',2),('block_ranges','target',2)]:
        for rec in S[k]:
            l,h,d=rec[typ:typ+3]
            yield i,l,h,d
def inventory():
    for fn,d in AUX.items():yield 'auxiliary/'+fn,d
    for z in S['files']+S['block_files']:yield 'exports/'+z['url'].rsplit('/',1)[1],z['sha256']
    seen=set()
    for i,l,h,d in ranges():
        if (i,l,h) in seen:continue
        seen.add((i,l,h))
        yield 'ranges/'+i+f'/{l:012d}_{h:012d}.bin',d
def fetcher(folder):
    def checked(rel,d):
        p=(folder/rel).resolve()
        need(p.is_relative_to(folder) and p.is_file(),'Missing or out-of-scope '+rel)
        b=p.read_bytes()
        need(sha(b)==d,'Unexpected bytes in '+rel)
        return b
    def read_at(key,a,b,d):
        f=folder/('ranges/'+key+f'/{a:012d}_{b:012d}.bin')
        if f.is_file():return checked(f.relative_to(folder).as_posix(),d)
        p=(folder/S[key]['url'].rsplit('/',1)[-1]).resolve()
        need(p.is_relative_to(folder) and p.is_file() and p.stat().st_size==S[key]['bytes'],'Matrix required for unprovided range '+d)
        with p.open('rb') as matrix:
            matrix.seek(a);z=matrix.read(b-a+1)
        need(sha(z)==d,'Changed matrix bytes '+d)
        return z
    return checked,read_at
class RangeFile(io.RawIOBase):
    def __init__(self,total,chunks):
        self.total=total;self.pos=0;self.chunks=chunks
    def tell(self):return self.pos
    def seekable(self):return True
    def readable(self):return True
    def seek(self,offset,whence=0):
        self.pos=[0,self.pos,self.total][whence]+offset
        need(self.pos>=0,'Negative position')
        return self.pos
    def readinto(self,b):
        n=0
        while n<len(b):
            sel=[(a,v) for a,v in self.chunks if a<=self.pos<a+len(v)]
            need(sel,'HDF5 read outside archived metadata ranges. Match h5py and HDF5 versions.')
            start,arr=sel[0];block=arr[self.pos-start:self.pos-start+len(b)-n]
            b[n:n+len(block)]=block
            self.pos+=len(block);n+=len(block)
        return n
def equal(x,y,where):
    if isinstance(x,dict):
        need(set(x)==set(y),'Keys in '+where)
        for k in x:equal(x[k],y[k],where+'/'+k)
    elif isinstance(x,(tuple,list)):
        need(len(x)==len(y),'Count in '+where)
        for i,(a,b) in enumerate(zip(x,y)):equal(a,b,where+'/'+str(i))
    elif isinstance(x,float):
        need(isinstance(y,(float,int)) and math.isclose(x,y,rel_tol=1e-10,abs_tol=1e-12),'Numeric difference in '+where)
    else:need(x==y,'Character or integer difference in '+where)
def rebuild(checked,read_at,dest):
    import numpy as np,h5py,scipy
    from control_math import parse,tests,gene_map,read_display,write
    from functional_checks import signal
    from calibrate_v2 import calibrate,uncompressed,digest_axis,inspect_catalogue
    dest.mkdir(exist_ok=False,parents=True)
    fac=[f for f in S['files'] if f['panel']!='TR']
    xfiles=S['block_files'];allp=set(u for f in fac for u in f['profiles'])
    def grab(z):return checked('exports/'+z['url'].rsplit('/',1)[-1],z['sha256'])
    def aux(k):return checked('auxiliary/'+k,AUX[k])
    def rows(k):
        return list(csv.DictReader(io.StringIO(aux(k).decode('utf-8-sig')),delimiter='\t'))
    symbols=gene_map(aux('geneinfo_beta.txt'))
    feat={r['gene_id']:r['feature_space'] for r in rows('geneinfo_beta.txt')}
    display=read_display(aux('benchmarking_deg_NR1I2_L1000_CRISPR_KO_batch.ipynb'))
    need({k for k,g,d in display}=={u for f in fac if f['panel']=='NB' for u in f['profiles']},'Displayed profiles')
    cats=inspect_catalogue(rows('L1000_Controls.tsv'),fac,xfiles)
    nt=rows('NR1I2_L1000_CRISPRKO_data.tsv')
    sel={z['persistent_id'] for z in nt if (z['cell_line'],z['pert_name'],z['pert_type'],z['data_level'],z['pert_time'])==('MCF7.311','NR1I2','CRISPR Knockout','3','96 h')}
    need(sel=={z['url'] for z in S['files'] if z['panel']=='TR'},'NR1I2 catalogue')
    def axis(k,count):
        blocks=[(i,read_at(k,i,j,h)) for i,j,h in S['metadata_'+k]]
        s=RangeFile(S[k]['bytes'],blocks)
        with h5py.File(s,'r') as h:
            r=uncompressed(h,s)
            c={q.decode():i for i,q in enumerate(h['0/META/COL/id'][:])}
            x=h['0/DATA/0/matrix']
            need(x.shape==(count,12328) and len(c)==count,'Source dimensions')
            if k=='control':
                need(x.dtype==np.dtype('<f8') and x.id.get_offset()==6003 and x.chunks is None,'Control type')
            else:need(x.chunks==(262,1000) and x.dtype==np.dtype('<f4') and x.compression=='gzip','Target type')
        return r,c
    rid,cid=axis('control',188708)
    tids,xid=axis('target',420583)
    need(set(rid)==set(tids) and len(set(tids))==12328,'Gene membership')
    prior=defaultdict(set)
    for k in cid:
        it=re.match(r'^(XPR\d+_MCF7\.311_96H)_.+:([^:]+)$',k)
        if it:prior[it[1]].add(it[2])
    need({p:min(v) for p,v in prior.items()}=={z['plate']:z['well'] for z in H['plates']},'Historical wells')
    ctl={}
    for lo,hi,d,ps in S['ranges']:
        data=read_at('control',lo,hi,d)
        need(len(data)==len(ps)*12328*8==hi-lo+1,'Control range shape')
        for i,k in enumerate(ps):
            need(lo+i*12328*8==6003+cid[k]*12328*8,'Source profile offset')
            if k not in allp:continue
            val=np.frombuffer(data,dtype='<f8',count=12328,offset=i*12328*8)
            if k in ctl:need(np.array_equal(ctl[k],val),'Duplicate source discrepancy')
            ctl[k]=val
    def blocks(keys,n,which):
        A={k:np.full(n,np.nan) for k in keys}
        for i,j,l,h,d in S[which]:
            b=read_at('target',l,h,d)
            x=np.frombuffer(zlib.decompress(b),dtype='<f4').reshape((262,1000))
            for u in keys:
                if i<=xid[u]<i+262:
                    size=min(n-j,1000);A[u][j:j+size]=x[xid[u]-i,:size]
        need(all(np.isfinite(v).all() for v in A.values()),'Target source coverage')
        return A
    tr=[z for z in S['files'] if z['panel']=='TR']
    tg=blocks([u for f in tr for u in f['profiles']],12328,'target_ranges')
    need(all(xid[u]==i for u,i in S['block_index'].items()),'Block identifiers')
    block=blocks(S['block_index'],1000,'block_ranges')
    targets={};tv=[];tp=np.argsort(np.asarray(tids,dtype='int64'))
    for z in tr:
        sy,p,X=parse(grab(z),z['sha256'])
        need(sy==[symbols[g] for g in tids] and p==z['profiles'],'Target labels or columns')
        for j,k in enumerate(p):
            x=X[:,j];targets[k]=x
            d=np.abs(x-tg[k]);e=np.abs(x-tg[k][tp])
            tv.append([k,float(d.max()),float(e.max()),int(np.sum(d>1e-6)),xid[k]])
    stats=tests((rid,symbols,fac,dict(old=H,cid=cid,display=display,target=targets,tids=tids,tv=tv)),grab,ctl)
    more=signal(rid,symbols,fac,grab,xfiles,ctl,tids,block,targets,tg,feat,tv,S['block_eligible'])
    cal=calibrate(rid,tids,symbols,feat,fac,grab,ctl,targets,stats['ctr'])
    cal.update(catalogue=cats,axis=[digest_axis(rid),digest_axis(tids)],identical_positions=sum(i==j for i,j in zip(rid,tids)))
    for f,rd in [('control_results.json',stats),('comparator_results.json',more),('calibration.json',cal)]:
        write(dest/f,rd)
        equal(get(f),rd,f)
    info=dict(result='PASS',scope='302 control columns, 88 target columns, archived display and downstream diagnostics. Other historical profiles are ledger only.',
              compared=[302,82,6,100],python=platform.python_version(),numpy=np.__version__,h5py=h5py.__version__,hdf5=h5py.version.hdf5_version,scipy=scipy.__version__,
              aggregate_hashes={p.name:sha(p.read_bytes()) for p in dest.glob('*.json')},adapter_sha256=sha(Path(__file__).read_bytes()))
    write(dest/'source_replay_report.json',info)
    print('Numerical source replay passed across all three result files.')
if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--inventory',action='store_true')
    ap.add_argument('--input',type=Path);ap.add_argument('--out',type=Path)
    opt=ap.parse_args()
    if opt.inventory:
        print('relative_path\tsha256')
        for k,v in inventory():print(k,v,sep='\t')
    elif opt.input and opt.out:
        src=opt.input.resolve();dest=opt.out.resolve()
        need(dest!=src and not dest.is_relative_to(src) and not dest.is_relative_to(BASE/'inputs'),'Fresh output required')
        rebuild(*fetcher(src),dest)
    else:ap.error('Use --inventory, or supply --input and --out')
