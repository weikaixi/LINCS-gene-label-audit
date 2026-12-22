"""Simple baseline check. No row-level values written."""
import zipfile,io,csv,gzip,sys,json,collections,hashlib
from pathlib import Path
import numpy as np
from urllib.request import urlopen,Request
folder=Path(__file__).resolve().parent
assert __debug__ and hashlib.sha256((folder/'geo.py').read_bytes()).hexdigest()=='371b1933e73108520adc2a4608ce8881ccc757193fa5c34e832a451449e17297'
sys.path.insert(0,str(folder));import geo as g
import scipy,scipy.stats as st
s=Path(sys.argv[1]);ip=folder/'inputs'
if not ip.exists():
 kit=s.parent/'sd_stratified__2026-12-19__v05/reviewer02'
 gene=s.parent/'public_external_perturbation_sources__2026-12-15__v27/geneinfo_beta.txt'
 doc=Path('docs')/s.name
else:kit=Path(sys.argv[2]);gene=Path(sys.argv[3]);doc=ip
g.root=s/'G2';g.root.mkdir();g.ledger=[];g.failures=[]
meta=dict(utc=g.utc(),schema='EXT.5B',code=g.sha(Path(__file__).read_bytes()),numpy=np.__version__,scipy=scipy.__version__,python=sys.version,raw=False)
g.pin(doc/'mcf7.md','b56573536673ed0ab8db11d7b6e60de65b643df3d50edd76d6b2cc12db52cc7c')
g.pin(doc/'mcf7_specificity.md','fb7cd1fee3c8b0218b64cb4a286adc25f07596bc0834902b1789a54d3106bafb')
rna_old=g.pin(s/'F/sources.tsv' if not ip.exists() else ip/'F_sources.tsv','70ff2fc7671554f63c1daf6144653660d021ce7e3bdcfb5f14f9a3a6a3480a7c')
rna_hash={r['id']:r['sha256']for r in g.tab(rna_old)if r['id'].startswith('GSM')}
K=kit/'stratified'
run=json.loads(g.pin(K/'live/result.json','c0834e8560b637904f42f4f535bff922869e54d8094c7d563b72ab2711ce9c15'))
requests={r['id']:r for r in g.tab(g.pin(K/'live/requests.tsv','9c335fea4689dab0094d54a0240873e97368452df879bc2599bdbe9f05f2cd45'))}
allprofiles=[r for r in g.tab(g.pin(K/'live/profiles.tsv','2b2813b3e71ea79d0778d125f7d647aa6401a316f4cbf791082274b8dcc72e4a')) ]
def rows(x):return list(csv.DictReader(io.StringIO(x.decode('utf-8-sig'))))
mp=np.array([int(r['control_source']) for r in rows(g.pin(K/'inputs/positions.csv','e3ee1d9aa0f82aff3aa34b8f62abfe1394b8a459a16e76c4e63a0fe8ca64e9c0'))])
info=g.tab(g.pin(gene,'e739d06bad42ff9285c00b778e65d8999425062a3375cc7e7cdab0e7154490b5'))
genes={r['gene_id']:r['gene_symbol']for r in info};ids=sorted(genes)
assert len(ids)==len(info)==12328 and g.vhash(ids)==run['axis_hash_lf_noeol']['rid']
sym=[genes[x]for x in ids];assert g.vhash(sym)==run['axis_hash_lf_noeol']['labels']
with zipfile.ZipFile(io.BytesIO(g.pin(kit/'initial/SourceTables.zip','00812d6c55b96db3aab4b793083940a635b14579ea82f89ed41d08997600ed36')))as zz:
 lm={r['gene_id']for r in rows(zz.read('reproduction/outputs/S27_landmark_order.csv'))}
assert len(lm)==978 and lm=={r['gene_id']for r in info if r['feature_space']=='landmark'}
def fetch(k,u=None):
 a=requests[k] if u is None else {}
 if a:u=a['url']
 assert u.startswith(('https://ftp.ncbi.nlm.nih.gov/geo/samples/','https://lincs-dcic.s3.amazonaws.com/','https://s3.amazonaws.com/macchiato.clue.io/'))
 h={'User-Agent':'DataIntegrityMethods/1.0','Accept-Encoding':'identity'}
 if a:h['If-Match']=a['observed_etag']
 n=int(a.get('received',350000));cr=None
 if a.get('start'):
  start=int(a['start']);end=start+n-1;h['Range']='bytes='+str(start)+'-'+str(end);cr='bytes '+str(start)+'-'+str(end)+'/'+str(run['source_size'])
 led=dict(id=k,url=u,utc=g.utc(),window=h.get('Range',''));g.ledger.append(led)
 with urlopen(Request(u,headers=h),timeout=45) as f:
  assert f.status==(206 if cr else 200) and (not cr or cr==f.headers.get('Content-Range'))
  z=f.read(n+1);assert len(z)<=n
  led.update(length=len(z),sha256=g.sha(z),http=f.status,etag=f.headers.get('etag',''))
  if a:assert len(z)==n and led['sha256']==a['sha256'] and led['etag']==a['observed_etag']
 if u.startswith('https://ftp.'):assert g.sha(z)==rna_hash[k]
 return z
def corr(a,b):return float(st.spearmanr(a,b).statistic)
tests=[];qc=[]
g.pin(doc/'simple.md','fc59f595b5a17b41079e4c3ad90c2ae0bc4e36e933754f559db60915ef368cf7')
g.pin(doc/'coverage.md','a75d3124d5adddda6e23a0951f5b3e42c1193c62a0b8aeec10a5705110b6d2fd')
cp=kit/'companion'
assert g.sha((cp/'identify.py').read_bytes())=='f61571c22189d92980d9e3cc9f516976ad2c292b5fe1e65089b367944c7a882d'
sys.path.insert(0,str(cp))
from identify import infer
def lines(key):
 prof=[q for q in allprofiles if q["key"]==key]
 h,*tt=list(csv.reader(io.StringIO(gzip.decompress(fetch(key)).decode('utf-8-sig')),delimiter='\t'))
 assert h[0]=='symbol' and h[1:]==[t['profile']for t in prof] and len(prof) in (2,3) and [r[0]for r in tt]==sym
 y=np.array([r[1:]for r in tt],float)
 x=np.stack([np.frombuffer(fetch('ref_'+t['source_index']),dtype='<f8')for t in prof],1)
 assert x.shape==y.shape==(12328,len(prof)) and np.isfinite(x).all() and np.isfinite(y).all()
 valid=mp>=0;assert valid.sum()==12326 and abs(x[mp[valid]]-y[valid]).max()<=1e-5
 qc.append(dict(source=key,profiles=len(prof),n_mapping=int(valid.sum()),max_mapping=float(abs(x[mp[valid]]-y[valid]).max())))
 return x,y,h[1:]
def tuplemap(a,b):
 def askeys(c):return [r.tobytes()for r in c.astype('<f8')]
 u,v=askeys(a),askeys(b)
 p,q=collections.Counter(u),collections.Counter(v)
 loc={r:i for i,r in enumerate(u)}
 return np.array([loc[z] if q[z]==p[z]==1 else -1 for z in v])
def do():
 keys=('R001','R013','R025','R037','R049')
 triples=[lines(key)for key in keys]
 x,y=[np.hstack([r[q]for r in triples])for q in (0,1)]
 p=sum([r[2]for r in triples],[]);assert len(set(p))==len(p)==13
 tags=np.array(sum([[l]*len(t[2])for l,t in zip(keys,triples)],[]))
 order=g.sort_idx(p,'column','LINCS13')
 numeric=np.argsort(np.asarray(ids,dtype=np.int64));ix=np.flatnonzero(mp<0);jx=numeric[ix]
 assert (numeric[mp>=0]==mp[mp>=0]).all() and set(jx)==set(range(len(mp)))-set(mp[mp>=0])
 print('AMBIGUOUS',ix,jx,[sym[j]for j in jx])
 d=abs(x[jx[0]]-x[jx[1]])
 meta.update(ambiguous_symbols=[sym[j]for j in jx],ambiguous_export=ix.tolist(),source_positions=jx.tolist(),n_separated=int((d>1e-5).sum()))
 for name,ac,hd in [('six',order[:6],order[6:])]+[(q,np.flatnonzero(tags!=q),np.flatnonzero(tags==q))for q in keys]:
  X=x[:,ac];Y=y[:,ac]
  for rule,q in [('interval',infer(X,Y,1e-5)[0]),('round5',tuplemap(np.round(X,5),np.round(Y,5)))]:
   yes=q>=0;overlap=yes&(mp>=0)
   V=abs(x[q[yes]][:,hd]-y[yes][:,hd])
   t=dict(held_file=name,rule=rule,anchor_n=len(ac),held_n=len(hd),assigned=int(yes.sum()),unassigned=int((~yes).sum()),historical_disagree=int((q[overlap]!=mp[overlap]).sum()),integer_disagree=int((q[yes]!=numeric[yes]).sum()),pair_assigned=int(yes[ix].sum()),sep_ac=int((d[ac]>1e-5).sum()),sep_hd=int((d[hd]>1e-5).sum()),strict_ac=int((d[ac]>2e-5).sum()),strict_hd=int((d[hd]>2e-5).sum()),entries=V.size,held_over=int((V>1e-5).sum()),held_max=float(V.max()))
   tests.append(t);print(*list(t.values())[:-1])
try:do()
except Exception as e:g.fail('G2',e);raise
finally:
 for kind,values in [('sources',g.ledger),('checks',tests),('eligibility',qc)]:g.table(kind+'.tsv',values)
 meta.update(end=g.utc(),body_bytes=sum(r.get('length',0) for r in g.ledger),errors=g.failures)
 g.dump('run.json',meta)
