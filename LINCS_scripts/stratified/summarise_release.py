from pathlib import Path
import csv,io,sys,datetime,platform,time,re,json,hashlib,collections,statistics,math,itertools,functools,concurrent.futures as cf
from urllib.request import urlopen,Request
from urllib.parse import quote,urlencode
from xml.etree import ElementTree as ET
def sha(x):return hashlib.sha256(x).hexdigest()
def get(u,cap=2000000,timeout=22,headers={},method='GET'):
 try:
  with urlopen(Request(u,headers={'User-Agent':'DataIntegrityMethods/1.0','Accept-Encoding':'identity',**headers},method=method),timeout=timeout) as f:
   b=f.read(cap+1)
   return dict(status=f.status,sha256=sha(b),size=len(b),length=f.headers.get('Content-Length'),etag=f.headers.get('ETag'),truncated=len(b)>cap,body=b)
 except Exception as e:return dict(error=str(e))
def run(ns,n=3,**kw):
 with cf.ThreadPoolExecutor(max_workers=n) as pool:return dict(zip(ns,pool.map(lambda u:get(u,**kw),ns.values())))
def txt(v):return ''.join(v.itertext()) if v is not None else ''
def rec(z):return {k:v for k,v in z.items() if k!='body'}
def tab(p):return list(csv.DictReader(p.open(encoding='utf-8'),delimiter='\t'))
def tsv(p,d):
 with p.open('x',encoding='utf-8',newline='') as f:
  w=csv.DictWriter(f,fieldnames=list(dict.fromkeys(k for x in d for k in x)),delimiter='\t');w.writeheader();w.writerows(d)
def dump(p,d):
 with p.open('x',encoding='utf-8') as f:json.dump(d,f,ensure_ascii=False,indent=2)
def utc():return datetime.datetime.now(datetime.timezone.utc).isoformat()
root=Path(sys.argv[1]);out=root/'checked_estimates';out.mkdir()
L=root/'live'
meta=json.loads((L/'result.json').read_bytes())
F=tab(L/'files.tsv');P=tab(L/'profiles.tsv');W=tab(L/'requests.tsv')
ip=Path(__file__).parent/'inputs'
src=ip if ip.exists() else Path('outputs/ko_full_library__2026-12-19__v01/sd_scope')
frame=tab(src/'sampling_frame.tsv')
pool=tab(src/'candidate_urls.tsv')
assert len(F)==len(pool)==60 and len(set(t['key'] for t in F))==len(F)
assert len({r['profile'] for r in P})==len(P)
assert all(r['observed_etag']==r['etag_expected'] and int(r['received'])==int(r['n']) for r in W)
assert all(t['correct_labels']=='1' for t in F)
assert all(t['scalar_ok']=='1' for t in P if t['verdict']!='incomplete')
assert len({r['id'] for r in W if r['id'].startswith('ref_')})==sum(x['verdict']!='incomplete' for x in P)
assert all(w['http']=='206' if w['start'] else w['http']=='200' for w in W)
keys={x['id']:x for x in W};eligible={t['stratum']:int(t['n_batches']) for t in frame}
for t,r in zip(F,pool):
 assert all(t[x]==r[x] for x in ['stratum','rank','batch','raw_label','batch_size','address_weight'])
 assert keys[t['key']]['sha256']==t['sha256']
 assert abs(float(t['address_weight'])-eligible[t['stratum']]*int(t['batch_size'])/12)<1e-10
 q=[w for w in P if w['key']==t['key']]
 assert len(q)==int(t['columns']) and sum(k['verdict']!='incomplete' for k in q)==int(t['complete'])
 for v in q:
  if v['verdict']=='incomplete':continue
  assert keys['ref_'+v['source_index']]['sha256']==v['source_hash']
  assert (v['verdict']=='integer_only')==(float(v['max_displayed'])>1e-5>=float(v['max_integer']))
  assert (int(v['map_n'])==12326 and int(v['map_fail'])==0)
 assert (t['status']=='integer_only')==all(u['verdict']=='integer_only' for u in q)
def lower(k,n,alpha):
 # Invert the bounded without-replacement upper-tail Chernoff inequality. Includes k=n.
 if k==0:return 0.
 if k==n:return alpha**(1/n)
 v=k/n;left=0.;right=v
 for _ in range(90):
  p=(left+right)/2.
  u=v*math.log(v/p)+(1-v)*math.log((1-v)/(1-p))
  if n*u>-math.log(alpha):left=p
  else:right=p
 return left
def ratio(A,key):
 w=lambda r:float(r['address_weight']) if key=='address' else eligible[r['stratum']]/12.
 n=sum(w(r) for r in A);c=sum(w(r) for r in A if r['status']!='incomplete');s=sum(w(r) for r in A if r['status']=='integer_only')
 return dict(estimator=key,target_population=('remaining catalogue addresses' if key=='address' else 'remaining batches'),sum_weights=n,success_weight=s,coverage=c/n,among_complete=s/c,missing_as_no=s/n,missing_as_yes=(s+(n-c))/n)
D=[]
for g,N in eligible.items():
 a=[t for t in F if t['stratum']==g];n=len(a);k=sum(t['status']=='integer_only' for t in a)
 if not n:
  assert not N;continue
 assert n==12;keys0={t['key'] for t in a};cols=[w for w in P if w['key'] in keys0 and not w['reason']]
 D.append(dict(stratum=g,batches=N,frame_addresses=next(t['n_addresses'] for t in frame if t['stratum']==g),drawn=n,integer_only=k,displayed_only=sum(t['status']=='displayed_only' for t in a),incomplete=sum(t['status']=='incomplete' for t in a),other=n-k-sum(t['status'] in ['incomplete','displayed_only'] for t in a),column_count=sum(int(t['columns']) for t in a),complete_columns=len(cols),unique_tokens=len({r['raw_label'] for r in a}),verified_tokens=len({r['raw_label'] for r in a if r['status']=='integer_only'}),worst_integer=max(float(r['max_integer']) for r in cols),bound_95=lower(k,n,.05),bound_simultaneous=lower(k,n,.01)))
B=sum(i['batches']*i['bound_simultaneous'] for i in D)/sum(eligible.values())
tsv(out/'strata.tsv',D);w=[ratio(F,s) for s in ('address','batch')];tsv(out/'weights.tsv',w)
a=[r for r in P if r['verdict']!='incomplete']
info=dict(utc=utc(),python=sys.version,code=sha(Path(__file__).read_bytes()),input_hash={r.name:sha(r.read_bytes()) for r in [src/'sampling_frame.tsv',src/'candidate_urls.tsv',L/'files.tsv',L/'profiles.tsv',L/'requests.tsv',L/'rotated.tsv',L/'result.json']},batch_lower_95_simultaneous=B,unique_labels=len({r['raw_label'] for r in F}),complete_labels=len({r['raw_label'] for r in F if r['status']=='integer_only'}),min_displayed=min(float(r['max_displayed']) for r in a),max_displayed=max(float(r['max_displayed']) for r in a),pairs=len(a)*(len(a)-1)//2,estimates=w,scope='Conditional on the frozen remaining catalogue. Distinct directory tokens need not be distinct cell lines. Address bounds are missing-outcome sensitivity only.')
dump(out/'analysis.json',info)
print(w,B,info['min_displayed'],info['pairs'])
print([(i['stratum'],i['integer_only'],i['bound_95'],i['bound_simultaneous'])for i in D])