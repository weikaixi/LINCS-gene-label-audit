"""Documented DepMap release comparison. Expression row comparison, no storage of matrix rows."""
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
g.pc=pc;g.root=s/('E_test' if sys.argv[2]=='test' else 'E');g.root.mkdir();g.ledger=[];g.gate=[];g.obs=[];g.controls=[];g.diagnostics=[];g.failures=[];g.shapes=[]
meta=dict(utc=g.utc(),schema='EXT.3B',code=g.sha(Path(__file__).read_bytes()),adapter=g.sha((folder/'geo.py').read_bytes()),np=np.__version__,python=sys.version,raw=False)
g.pin(doc/'external_pair.md','2daac95fdfd0b58ea385955ab9b7ef0501e9324c142eb9dd7a628015a8da2087')
ss=json.loads(g.pin(ip/'dep21.json','3c8f191cdbbeb7acf20976760c3f3d8d7b7af75577f36dc515c301bfff72c99e'))
def choose(k):
 a=[f for f in ss[k]['files'] if f['name']=='CCLE_expression_proteincoding_genes_expected_count.csv']
 g.require(len(a)==1,'one table');return a[0]
def finish():
 for kind,values in [('sources',g.ledger),('checks',g.obs),('features',g.shapes),('pairs',g.gate)]:g.table(kind+'.tsv',values)
 meta.update(end=g.utc(),body_bytes=sum(r.get('length',0) for r in g.ledger),errors=g.failures)
 g.dump('run.json',meta)

assert __debug__ and sys.argv[2] in ('test','live')
g.pin(doc/'full_pair.md','cb35a9a91b3f78db4768a1a86d8e10e5a732a4858df3d2284dadb96651323c89')
assert [g.sha((kit/q).read_bytes())for q in ('identify.py','match_rows.py','paired_check.py')]==['f61571c22189d92980d9e3cc9f516976ad2c292b5fe1e65089b367944c7a882d','1e1e1c7de719d2d8be499eb53e67d3ab78014d3cbb7d7bcb06b71c99fc869784','08528b1fb8726688f35cb3f91db714c7d94b11ce5e31284e3ea85fcc3b9794f1']
meta.update(mode=sys.argv[2]);target=['ACH-001096','ACH-001196']
def read(k):
 f=choose(k);u=f['download_url'];n=int(f['size']);assert u=='https://ndownloader.figshare.com/files/'+str(f['id'])
 t=dict(release=ss[k]['doi'],url=u,expected=n,utc=g.utc(),reported_md5=f['computed_md5']);g.ledger.append(t)
 with urlopen(Request(u,headers={'Accept-Encoding':'identity','User-Agent':'DataIntegrityMethods/1.0'}),timeout=120) as a:
  assert a.status==200 and int(a.headers.get('Content-Length',n))==n
  data=a.read(n)
 t.update(sha256=g.sha(data),md5=hashlib.md5(data).hexdigest(),length=len(data))
 assert len(data)==n and t['md5']==t['reported_md5']
 buff=io.BytesIO(data);del data
 rd=csv.reader(io.TextIOWrapper(buff,encoding='utf-8-sig',newline=''),strict=True)
 head=next(rd)[1:];assert len(head)==19177 and all(z.strip()==z and z for z in head) and len(set(head))==len(head)
 rows=[];values=[]
 for z in rd:
  assert len(z)==len(head)+1 and re.fullmatch('ACH-[0-9]+',z[0])
  rows.append(z[0]);values.append(np.array([g.fvalue(x) for x in z[1:]],dtype=np.float64))
 assert len(set(rows))==len(rows)
 f=np.stack(values)
 g.shapes.append(dict(doi=ss[k]['doi'],nrows=len(rows),columns=len(head),valid_target_ids=sum(i in rows for i in target),row_hash=g.vhash(rows),column_hash=g.vhash(head),na=int((~np.isfinite(f)).sum())))
 print('parsed',k,len(rows),len(head),flush=True);return (rows,head,f)
def makeids(x,mode):
 if mode=='exact':return x
 return [(m.group(1) if (m:=re.search(r'\(([0-9]+)\)$',e)) else '')for e in x]
def common(x,y):
 yy={a:i for i,a in enumerate(y)};cx=collections.Counter(x);cy=collections.Counter(y)
 a=[i for i,w in enumerate(x) if w and cx[w]==cy[w]==1]
 return a,[yy[x[i]] for i in a],[x[i] for i in a]
def exact_index(x,y):
 a=[g.sha(row.tobytes())for row in x];b=[g.sha(row.tobytes())for row in y]
 u,v,r=common(a,b);m=np.full(len(x),-1,dtype=int);m[v]=u
 assert np.array_equal(x[u],y[v]);return m
def examine(old,new,mode):
 a,b,r=common(old[0],new[0])
 i,j,u=common(makeids(old[1],mode),makeids(new[1],mode))
 rec=dict(mode=mode,candidates=len(r),same_features=len(u),unmatched_old=len(old[1])-len(u),unmatched_new=len(new[1])-len(u),axis=g.vhash(r))
 g.gate.append(rec)
 assert all(q in r for q in target)
 x=old[2][np.ix_(a,i)];y=new[2][np.ix_(b,j)]
 use=np.isfinite(x).all(0)&np.isfinite(y).all(0)
 f=[z for z,ok in zip(u,use) if ok];assert len(f)>=2
 x=x[:,use];y=y[:,use];order=g.sort_idx(f,'column','DepMap21');cut=len(f)//2;anc=order[:cut];held=order[cut:]
 ids=[r.index(z) for z in target];baseline=exact_index(x,y)
 rec.update(nonfinite_masked=len(u)-len(f),features=len(f),anchors=cut,held=len(held),anchor_digest=g.vhash([f[k]for k in anc]),hash_assigned=int((baseline>=0).sum()),hash_swapped=bool(baseline[ids].tolist()==ids[::-1]))
 result=pc.check((r,f,x),(r,f,y),[f[k] for k in anc],1e-5);rr=result['position_check']
 mp=np.array(rr['export_to_reference']);yes=mp>=0
 over=np.sum(np.abs(x-y)>1e-5,axis=1)
 err=np.full(len(r),-1);err[yes]=np.sum(np.abs(y[yes][:,held]-x[mp[yes]][:,held])>1e-5,axis=1)
 assert int(err[yes].sum())==(rr['entries_above_tolerance'] or 0)
 rec.update(**rr['counts'],direct_fail=int(over.sum()),direct_conflict_lines=int((over>0).sum()),moved=rr['displaced_among_unique'],assigned_tests=rr['entries_tested'],held_fail=rr['entries_above_tolerance'],supported=bool(mp[ids].tolist()==ids[::-1] and np.all(err[ids]==0) and np.all(over[ids]>0)))
 for z,ii in enumerate(ids):
  jj=ids[1-z];q=dict(mode=mode,line=target[z],direct_fail=int(over[ii]),mapped_to_other=bool(mp[ii]==jj),one_coord=int((np.abs(x[:,anc[0]]-y[ii,anc[0]])<=1e-5).sum()),hash_other=bool(baseline[ii]==jj),cross_anchor_fail=int((abs(x[jj,anc]-y[ii,anc])>1e-5).sum()),cross_held_fail=int((abs(x[jj,held]-y[ii,held])>1e-5).sum()),max_cross=float(abs(x[jj]-y[ii]).max()),direct_max=float(abs(x[ii]-y[ii]).max()))
  g.obs.append(q)
 mask=np.ones(len(r),bool);mask[ids]=False
 rec.update(background=len(r)-2,bg_direct_fail=int((over[mask]>0).sum()),bg_assigned=int((yes&mask).sum()),bg_moved=int((mask&yes&(mp!=np.arange(len(r)))).sum()),bg_held_fail_lines=int(((err>0)&mask).sum()))
 aa=y[ids[::-1]][:,anc].copy()
 for z,ii in enumerate(ids):y[ii,anc]=aa[z]
 # Same unordered pair of anchor vectors. Unique candidate sets remain identical after swapping their order.
 from identify import infer
 m,_=infer(x[:,anc],y[:,anc],1e-5)
 assert m[ids].tolist()==mp[ids[::-1]].tolist()
 for z,ii in enumerate(ids):g.obs[-2+z].update(changed_anchor_control_assigned=bool(m[ii]>=0),changed_anchor_control_held_fail=int((abs(x[m[ii],held]-y[ii,held])>1e-5).sum()) if m[ii]>=0 else None)
 print(rec,g.obs[-2:],flush=True)
try:
 if sys.argv[2]=='test':
  target=['T1','T2'];r=target+['T3','T4'];f=['K ('+str(i)+')' for i in range(10)]
  x=np.arange(40.).reshape(4,10);x[:,8]=np.nan
  z=[r,f,x],[r[::-1],f[::-1],x[[3,2,0,1],::-1]]
 else:
  assert sum(choose(k)['size'] for k in ss)==312367100
  z=read('14541774'),read('15160110')
 for mode in ('exact','id_only'):
  examine(*z,mode)
 if sys.argv[2]=='test':assert all(d['supported'] and d['nonfinite_masked']==1 and d['bg_moved']==0 for d in g.gate) and all(t['changed_anchor_control_held_fail']==5 for t in g.obs)
except Exception as e:
 g.fail('EXT3B',e)
 raise
finally:finish()
