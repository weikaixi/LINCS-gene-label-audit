"""Documented DepMap release comparison. Fixed terminal windows and initial header keys, no storage of matrix rows."""
from pathlib import Path
import sys,hashlib,collections,csv,io,json,re,traceback
import numpy as np
from urllib.request import urlopen,Request
folder=Path(__file__).resolve().parent
assert hashlib.sha256((folder/'geo.py').read_bytes()).hexdigest()=='371b1933e73108520adc2a4608ce8881ccc757193fa5c34e832a451449e17297'
sys.path.insert(0,str(folder));import geo as g
s=Path(sys.argv[1]);ip=folder/'inputs'
if not ip.exists():
 kit=s.parent/'sd_stratified__2026-12-19__v05/reviewer02/companion'
 ip=s/'feasibility';doc=Path('docs')/s.name
else:kit=folder/'companion';doc=ip
sys.path.insert(0,str(kit))
import paired_check as pc
g.pc=pc;g.root=s/'D2';g.root.mkdir();g.ledger=[];g.gate=[];g.obs=[];g.controls=[];g.diagnostics=[];g.failures=[];g.shapes=[]
meta=dict(utc=g.utc(),schema='EXT.2B',code=g.sha(Path(__file__).read_bytes()),adapter=g.sha((folder/'geo.py').read_bytes()),np=np.__version__,python=sys.version,raw=False)
g.pin(doc/'amendment.md','6e367f6ce2ebdae1f0f24f5803fbf590667f1415801656346d4de406a38a4fd0')
ss=json.loads(g.pin(ip/'versions.json','d402a5ae2199c377888c4f76cb206b5f55e33be2587bbd79d0a3145cbce24bb3'))['sources']
g.pin(doc/'tail.md','8720f843e2f226383a85df4b0246a1dc7c1428d0c1018ea2c47584eb4a324886')
def take(f,n,start=0):
 u=f['download_url'];fid=f['id'];assert u=='https://ndownloader.figshare.com/files/'+str(fid)
 row=dict(file_id=fid,name=f['name'],bytes_full=int(f['size']),expected=n,url=u,utc=g.utc(),md5_reported=f['computed_md5']);g.ledger.append(row)
 with urlopen(Request(u,headers={'Range':'bytes='+str(start)+'-'+str(start+n-1),'Accept-Encoding':'identity','User-Agent':'DataIntegrityMethods/1.0'}),timeout=55) as resp:
  cr=resp.headers.get('Content-Range')
  row.update(status=resp.status,content_range=cr)
  g.require(resp.status==206 and cr=='bytes '+str(start)+'-'+str(start+n-1)+'/'+str(f['size']),'range')
  x=resp.read(n)
  g.require(len(x)==n,'bytes')
  row.update(length=n,sha256=g.sha(x))
  return x
def matrix(f,name):
 hd=take(f,65536).decode('utf-8-sig',errors='strict').rsplit(',',1)[0]
 g.require('"' not in hd and '\n' not in hd,'complex header')
 t=hd.split(',')[1:1025]
 g.require(len(set(t))==len(t)==1024 and all(t),'header')
 n=1000000 if name=='v4_reads' else 2000000
 tail=take(f,n,f['size']-n)
 rd=csv.reader(io.StringIO(tail.split(b'\n',1)[1].decode('utf-8')));rows=[];values=[];h=['']+t
 for a in rd:
  g.require(len(a)==52401 and re.fullmatch('ACH-[0-9]+',a[0]) is not None,'not complete')
  rows.append(a[0]);values.append([g.fvalue(u) for u in a[1:1025]])
 x=np.array(values);g.require(bool(rows) and len(set(rows))==len(rows),'no unique cell lines')
 info=dict(view=name,features=len(t),columns_total=52401,duplicate_header_keys=len(t)-len(set(t)),complete_lines=len(rows),nonfinite=int((~np.isfinite(x)).sum()),ordered_header=g.vhash(t),line_set=g.vhash(sorted(rows)))
 g.shapes.append(info);print(name,len(rows),len(t),info['duplicate_header_keys'],info['nonfinite'])
 return rows,t,x
def calc(Q,key,key2):
 a,p,x=Q[key];b,q,y=Q[key2];rows=[n for n in a if n in b]
 u=collections.Counter(p);v=collections.Counter(q)
 j=[i for i,f in enumerate(p) if u[f]==v[f]==1]
 jj={l:i for i,l in enumerate(q)}
 f=[p[i] for i in j]
 z=dict(old=key,new=key2,shared_cells=len(rows),identical_header=p==q,shared_unique_features=len(f),source_unmatched=len(p)-len(f),target_unmatched=len(q)-len(f))
 g.gate.append(z)
 g.require(bool(f) and bool(rows),'no shared records')
 L=x[[a.index(n) for n in rows]][:,j];R=y[[b.index(n) for n in rows]][:,[jj[n] for n in f]]
 good=np.isfinite(L)&np.isfinite(R)
 z.update(n_complete=int(good.sum()),nonfinite=int((~good).sum()),direct_max=float(abs(L-R)[good].max()),exact_unequal=int(((L!=R)&good).sum()),over=int(((abs(L-R)>1e-5)&good).sum()))
 if key=='v3_expression' and key2=='v4_reads' and np.all(R[good]>=0):
  for sk,R2 in [('log2',np.log2(1+R)),('ln',np.log1p(R))]:
   e=np.abs(R2-L)[good];z[sk+'_max']=float(e.max());z[sk+'_over']=int((e>1e-5).sum())
 if len(rows)>=2 and good.all():
  g.score('DepMap20Q4',key+'_'+key2,rows,f,L,rows,f,R)
 print(z)
try:
 V={}
 for ver in ['3','4']:
  for k,key in [('CCLE_RNAseq_reads.csv','reads'),('CCLE_expression_full.csv','expression')]:
   items=sorted([f for f in ss[ver]['files'] if f['name']==k],key=lambda q:q['id'])
   assert len(items)==(1 if ver=='3' else 2) and len(set((a['size'],a['computed_md5']) for a in items))==1
   label='v'+ver+'_'+key
   try:
    V[label]=matrix(items[0],label)
   except Exception as e:g.fail(label,e)
 for k in ['v3_reads','v3_expression']:
  for u in ['v4_reads','v4_expression']:
   if k in V and u in V:
    try:calc(V,k,u)
    except Exception as e:g.fail(k+u,e)
finally:
 for kind,values in [('sources',g.ledger),('checks',g.obs),('features',g.shapes),('pairs',g.gate)]:g.table(kind+'.tsv',values)
 meta.update(end=g.utc(),body_bytes=sum(r.get('length',0) for r in g.ledger),errors=g.failures)
 g.dump('run.json',meta)
