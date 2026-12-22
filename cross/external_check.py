"""One pass over two known public DepMap byte streams. The historical analysis runs unchanged."""
import sys,hashlib,io,json,datetime,inspect,time,csv,platform,traceback,re,urllib.request as ur
from pathlib import Path
import numpy as np
from collections import Counter
import scipy,scipy.stats as st
from contextlib import contextmanager
import gzip
def digest(b):return hashlib.sha256(b).hexdigest()
def utc():return datetime.datetime.now(datetime.timezone.utc).isoformat()
folder=Path(__file__).resolve().parent
s=Path(sys.argv[1]);mode=sys.argv[2];assert __debug__ and mode in ['test','live']
ip=folder/'inputs' if (folder/'inputs').exists()else s/'feasibility'
doc=ip if (folder/'inputs').exists()else Path('docs')/s.name
ver=(doc/'full_pair_checks.md').read_bytes()
assert digest(ver)=='6dfac3442cae9f4aab309e89dea9af052d5dd25c436735552cfcbd6c3b8f79f1'
src=folder/'dep21.py';prog=src.read_bytes()
assert digest(prog)=='adb747e1c7388623b22949bef22b7eb35e79516044f8dda01e058fcc6b6b90c5'
z=(ip/'dep21.json').read_bytes()
assert digest(z)=='3c8f191cdbbeb7acf20976760c3f3d8d7b7af75577f36dc515c301bfff72c99e'
data=json.loads(z)
name='CCLE_expression_proteincoding_genes_expected_count.csv'
spec=[next(y for y in data[q]['files'] if y['name']==name)for q in ('14541774','15160110')]
assert [v['size']for v in spec]==[156290462,156076638]
root=s/('E_check' if mode=='live'else 'E_check_test')
if mode=='live':assert not (s/'E').exists()
root.mkdir(parents=True)
meta=dict(schema='EXT.3C',start=utc(),mode=mode,code=digest(Path(__file__).read_bytes()),primary=digest(prog),protocol=digest(ver),python=sys.version,os=platform.platform(),np=np.__version__,scipy=scipy.__version__,retained_rows=False,sources=[],errors=[],axes=[],partial=False)
def save(n,o):
 with (root/n).open('x',encoding='utf-8')as f:json.dump(o,f,ensure_ascii=False,indent=2,allow_nan=False)
def table(n,o):
 if not o:return
 with (root/(n+'.tsv')).open('x',encoding='utf-8',newline='')as f:
  a=csv.DictWriter(f,fieldnames=list(dict.fromkeys(k for row in o for k in row)),delimiter='\t',lineterminator='\n');a.writeheader();a.writerows(o)
def err(phase,e):
 meta['errors'].append(dict(phase=phase,exception=type(e).__name__,line=[(f.name,f.lineno)for f in traceback.extract_tb(e.__traceback__)[-5:]]))
 print('issue',meta['errors'][-1],flush=True)
memo={};attempted=set()
real=ur.urlopen
class ByteView(io.BytesIO):
 status=200
 def __init__(self,x):
  self.headers={'Content-Length':str(len(x))}
  super().__init__(x)
def capture(req,timeout=120):
 assert mode=='live'
 u=req.full_url;f=next(a for a in spec if a['download_url']==u);n=f['size']
 assert u=='https://ndownloader.figshare.com/files/'+str(f['id']) and u not in attempted
 attempted.add(u)
 row=dict(file_id=f['id'],start=utc(),expected=n,reported=f['computed_md5']);meta['sources'].append(row)
 with real(req,timeout=timeout)as response:
  assert response.status==200 and int(response.headers.get('Content-Length',n))==n
  x=response.read(n)
 row.update(end=utc(),received=len(x),md5=hashlib.md5(x).hexdigest(),sha256=digest(x))
 assert row['received']==n and row['reported']==row['md5']
 memo[u]=x
 print('verified',row['file_id'],len(x),row['sha256'],flush=True)
 return ByteView(x)
def parse(blob):
 from collections import Counter
 # Separate tokenisation and numeric conversion, independent of the primary reader.
 lines=iter(io.BytesIO(blob));hdr=next(csv.reader([next(lines).decode('utf-8-sig')]))[1:]
 y=[];names=[];nex=0;bad=0;alt=0
 for line in lines:
  if not line.strip():bad+=1;continue
  key,sep,numbers=line.partition(b',')
  label=key.decode('utf-8').strip('"')
  if not re.fullmatch('ACH-[0-9]+',label):nex+=1;continue
  values=numbers.strip().split(b',')
  if len(values)!=len(hdr):bad+=1;continue
  try:t=np.asarray(values,dtype='float64')
  except ValueError:
   alt+=1
   t=np.fromiter((float(a.strip(b'"')) if a.strip(b'"').strip().lower() not in {b'',b'na',b'n/a',b'nan',b'null',b'none',b'-',b'.',b'n.a',b'n.a.',b'#n/a',b'na/n'} else np.nan for a in values),float)
  names.append(label);y.append(t)
 a=dict(rows=len(names),keys=len(hdr),nonmatching_id=nex,bad_width_or_empty=bad,alternate_float_parse=alt,duplicate_lines=sum(c>1 for c in Counter(names).values()),duplicate_columns=sum(c>1 for c in Counter(hdr).values()))
 meta['axes'].append(a)
 assert len(y)
 return names,hdr,np.stack(y)
def pick(a,b):
 qa=Counter(a);qb=Counter(b)
 keys=sorted(x for x in qa.keys()&qb.keys()if x and qa[x]==qb[x]==1)
 ia={v:i for i,v in enumerate(a)};ib={v:i for i,v in enumerate(b)}
 return [ia[x]for x in keys],[ib[x]for x in keys],keys
def hashes(X,Y):
 def h(v):return [digest(row.astype('<f8',copy=False).tobytes())for row in v]
 a,b,_=pick(h(X),h(Y))
 assert np.array_equal(X[a],Y[b]);m=np.full(len(X),-1,dtype=int);m[b]=a
 return m
def candidates(X,Y):
 groups=np.ones((len(Y),len(X)),bool)
 for j in range(min(32,X.shape[1])):
  groups&=np.abs(Y[:,j:j+1]-X[None,:,j])<=1e-5
 t,u=np.nonzero(groups)
 for i in range(32,X.shape[1],128):
  ok=np.ones(len(t),bool)
  for a in range(0,len(t),4096):
   sl=slice(a,a+4096)
   ok[sl]=np.all(np.abs(Y[t[sl],i:i+128]-X[u[sl],i:i+128])<=1e-5,axis=1)
  t=t[ok];u=u[ok]
 a=np.bincount(t,minlength=len(Y));b=np.bincount(u,minlength=len(X))
 exact=(a[t]==1)&(b[u]==1)
 m=np.full(len(X),-1,dtype=int);m[t[exact]]=u[exact]
 return m,int((a==0).sum()),int((a>1).sum())
def stats(rule,m,x,y,hold):
 i=np.arange(len(x));yes=m>=0;chg=yes&(m!=i)
 fail=np.zeros(len(y),dtype=int);peak=0.
 for j in range(0,len(hold),512):
  cols=hold[j:j+512]
  v=abs(x[np.ix_(m[yes],cols)]-y[np.ix_(i[yes],cols)])
  if v.size:peak=max(peak,float(v.max()))
  fail[yes]+=(v>1e-5).sum(1)
 passed=yes&(fail==0);ch=passed&chg
 reciprocal=ch & (m[m]==i) & passed[m]
 return dict(rule=rule,unique=int(yes.sum()),held_per_line=len(hold),tested=int(yes.sum()*len(hold)),failed_entries=int(fail.sum()),held_max=peak if yes.any() and len(hold) else None,failed_lines=int((fail>0).sum()),passed_lines=int(passed.sum()),passed_same=int((passed&~chg).sum()),passed_moves=int(ch.sum()),reciprocal_pairs=int(reciprocal.sum()//2),other_moves=int((ch&~reciprocal).sum()),targets=bool(reciprocal[ids].all()and list(m[ids])==ids[::-1]))
def ranks(X,Y,label):
 # Compare targets with all reference lines. No candidate selection using identities.
 for k,i in enumerate(ids):
  rivals=ids[1-k];rho=[]
  v=st.rankdata(Y[i]);v=v-v.mean();nv=np.linalg.norm(v)
  for j in range(0,len(X),96):
   xx=st.rankdata(X[j:j+96],axis=1);xx-=xx.mean(axis=1,keepdims=True)
   with np.errstate(divide='ignore',invalid='ignore'):
    rho.extend((xx@v/nv/np.linalg.norm(xx,axis=1)).tolist())
  q=np.asarray(rho);a=q[i];b=q[rivals];z=np.delete(q,rivals)
  def f(v):return float(v) if np.isfinite(v)else None
  rank.append(dict(part=label,target=targets[k],nominal=f(a),nominal_rank=1+int((q>a).sum()) if np.isfinite(a)else None,crossed=f(b),crossed_rank=1+int((q>b).sum())if np.isfinite(b)else None,gap=f(b-np.nanmax(z)),top_ties=int((q==np.nanmax(q)).sum()),nonfinite=int((~np.isfinite(q)).sum())))
checks=[];rank=[];detail=[]
def compare(old,new):
 global ids
 a,b,labels=pick(old[0],new[0]);i,j,feat=pick(old[1],new[1])
 feat=np.asarray(feat);x=old[2][np.ix_(a,i)];y=new[2][np.ix_(b,j)]
 use=np.isfinite(x).all(0)&np.isfinite(y).all(0)
 f=feat[use].tolist();x=x[:,use];y=y[:,use]
 meta.update(shared_rows=len(labels),common_features=len(i),usable=len(f),dropped=int((~use).sum()),nominated_present=sum(t in labels for t in targets))
 assert len(f)>2
 ids=[labels.index(t)for t in targets if t in labels]
 assert len(ids)==2
 order=np.array(sorted(range(len(f)),key=lambda a:digest(('EXT1-20261219|column|DepMap21|'+f[a]).encode())))
 k=len(order)//2;ac=order[:k];hd=order[k:]
 meta['anchor_hash']=digest('\n'.join(f[j]for j in ac).encode())
 base=hashes(x,y);same=(abs(x-y)>1e-5).sum(1)
 for n in sorted(set([c for c in [1,2,4,8,16,32,64,256]if c<k]+[k])):
  ai=order[:n];hi=order[n:]
  m,z,r=candidates(x[:,ai],y[:,ai])
  d=stats('within_'+str(n),m,x,y,hi);d.update(no_match=z,ambiguous=r,competing=len(x)-z-r-d['unique'])
  checks.append(d)
 assert d['unique']+d['no_match']+d['ambiguous']+d['competing']==len(labels)
 print('independent',d,flush=True)
 for q,id in enumerate(ids):
  other=ids[1-q]
  detail.append(dict(line=targets[q],direct=int(same[id]),direct_anchor=int((abs(x[id,ac]-y[id,ac])>1e-5).sum()),direct_held=int((abs(x[id,hd]-y[id,hd])>1e-5).sum()),crossed=bool(m[id]==other),cross_anchors=int((abs(x[other,ac]-y[id,ac])>1e-5).sum()),cross_held=int((abs(x[other,hd]-y[id,hd])>1e-5).sum())))
 shift,_,_=candidates(x[:,hd],y[:,hd]);checks.append(stats('opposite_half',shift,x,y,ac))
 exact=hashes(x[:,ac],y[:,ac]);checks.append(stats('anchor_hash',exact,x,y,hd))
 checks.append(stats('full_hash',base,x,y,[]))
 meta.update(any_nominal_error=int((same>0).sum()),nominal_errors=int(same.sum()),matching_at_anchor_hash=int(((m>=0)&(m==exact)).sum()),matching_at_full_hash=int(((m>=0)&(m==base)).sum()),reversed_same=int(((m>=0)&(m==shift)).sum()),fingerprint_not_equal_to_matcher=int((m!=base).sum()))
 for mode0,c in [('anchor',ac),('held',hd)]:ranks(x[:,c],y[:,c],mode0)
 t=y.copy();t[np.ix_(ids,ac)]=y[np.ix_(ids[::-1],ac)]
 m0=hashes(x,t);cross,_,_=candidates(x[:,ac],t[:,ac])
 checks.append(stats('negative_anchor',cross,x,t,hd));checks.append(stats('negative_full_hash',m0,x,t,[]))
 meta['negative_hashed_assigned']=int((m0[ids]>=0).sum())
 meta['negative_anchor_assigned']=int((cross[ids]>=0).sum())
 if mode=='live' and (s/'E/pairs.tsv').is_file():
  raw=next(csv.DictReader((s/'E/pairs.tsv').open(encoding='utf-8'),delimiter='\t'))
  checks_paired={q:raw.get(q)==str(v)for q,v in dict(candidates=len(labels),same_features=len(i),features=len(f),anchors=k,anchor_digest=meta['anchor_hash'],hash_assigned=int((base>=0).sum()),unique=d['unique'],no_candidate=d['no_match'],multiple=d['ambiguous'],competing=d['competing'],direct_fail=meta['nominal_errors'],direct_conflict_lines=meta['any_nominal_error'],assigned_tests=d['tested'],held_fail=d['failed_entries'] if d['unique']else '').items()}
  meta['agreement']=checks_paired
  assert all(checks_paired.values())
try:
 if mode=='test':
  targets=['a','b'];h=['x'+str(i)for i in range(129)];q=np.random.default_rng(413).integers(1,901,(12,len(h))).astype(float)
  names=['a','b']+[str(i)for i in range(10)]
  t=q.copy();t[[0,1]]=q[[1,0]]
  compare((names,h,q),(names[::-1],h[::-1],t[::-1,::-1]))
  assert checks[-3]['targets']and meta['negative_hashed_assigned']==0 and checks[-2]['failed_lines']==2
 else:
  targets=['ACH-001096','ACH-001196']
  ur.urlopen=capture
  try:
   scope={'__file__':str(src),'__name__':'__main__'}
   exec(compile(prog,str(src),'exec'),scope)
  except Exception as e:
   meta['partial']=True;err('prelocked_primary',e)
  finally:ur.urlopen=real
  # Only an unattempted second object can be read if a first-object parsing error halted the original.
  for f in spec:
   u=f['download_url']
   if u not in attempted:
    with capture(ur.Request(u,headers={'Accept-Encoding':'identity','User-Agent':'DataIntegrityMethods/1.0'})):pass
  assert len(memo)==2 and sum(map(len,memo.values()))==312367100
  compare(*[parse(memo[a['download_url']])for a in spec])
except Exception as e:err('secondary',e);raise
finally:
 table('rules',checks);table('rank',rank);table('target_counts',detail)
 meta['end']=utc()
 save('run.json',meta)
 print('FINISH',mode,len(meta['errors']),meta.get('agreement',{}),flush=True)
