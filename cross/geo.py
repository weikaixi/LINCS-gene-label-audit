"""Public matrix consistency tests. Only ledgers and aggregate results are written."""
from pathlib import Path
import sys,subprocess,io,os,csv,hashlib,datetime,platform,time,re,json,collections,struct,math,gzip,zipfile,traceback,tarfile
import numpy as np
from urllib.request import urlopen,Request
def sha(x):return hashlib.sha256(x).hexdigest()
def utc():return datetime.datetime.now(datetime.timezone.utc).isoformat()
def require(q,r):
 if not q:raise ValueError(r)
def dump(f,z):
 with (root/f).open('x',encoding='utf-8') as fp:json.dump(z,fp,indent=2,ensure_ascii=False,allow_nan=False)
def tab(x):return list(csv.DictReader(io.StringIO(x.decode('utf-8-sig')),delimiter='\t'))
def table(n,z):
 if z:
  with (root/n).open('x',encoding='utf8',newline='') as f:
   w=csv.DictWriter(f,fieldnames=list(dict.fromkeys(k for r in z for k in r)),delimiter='\t',lineterminator='\n');w.writeheader();w.writerows(z)
def pin(n,h):
 a=n.read_bytes();require(sha(a)==h,'changed input '+n.name);return a
def sort_idx(ids,s,k):
 return np.array(sorted(range(len(ids)),key=lambda i:sha(('EXT1-20261219|'+s+'|'+k+'|'+ids[i]).encode('utf-8'))),dtype=int)
def vhash(keys):return sha('\n'.join(keys).encode())
tol=1e-5
anchor_hash='3279c7b78681208d07c25ee61a3c63ee54c8be9968626bc51f5ca5a01de02b0e'
def sources(inp):
 h=['b9fb18654a2c32f13d40d790ac4df532bb2534321f9e19c98d6703653dbf95f3','6f58ddf7e49d7028bda8839826808cd27ebb0abc31d345cc0a687326c9bb63d2','ba7ef261eedebbd05ad690d3da99ba12c5a6829cf770524912a127a70d1c43b6']
 l1,l2,j=[pin(inp/f,h0) for f,h0 in zip(('HEAD.tsv','HEAD2.tsv','biostudies.json'),h)]
 t={r['name']:r for r in tab(l1)+tab(l2) if r.get('status')=='200'}
 e=json.loads(j);key='E-GEOD-29893'
 for file,length in e[key]['sample_tables']:
  require(re.fullmatch(r'GSM\d+_sample_table.txt',file),'archive name')
  tag=file.split('_')[0]
  t[tag]=dict(name=tag,url=e[key+'_info']['httpLink']+'/Files/'+file,size=str(length))
 return t
def get(id):
 r=spec[id];u=r['url'];n=int(r['size'])
 require(u.startswith(('https://ftp.ncbi.nlm.nih.gov/geo/','https://ftp.ebi.ac.uk/biostudies/fire/','https://cf.10xgenomics.com/samples/')),'endpoint')
 require(id not in used,'already opened');used.add(id)
 status=dict(name=id,url=u,utc=utc(),expected_length=n);ledger.append(status)
 headers={'Accept-Encoding':'identity','User-Agent':'DataIntegrityMethods/1.0 contact via public web'}
 if r.get('etag'):headers['If-Match']=r['etag']
 with urlopen(Request(u,headers=headers),timeout=55) as resp:
  status.update(http=resp.status,etag=resp.headers.get('ETag',''),modified=resp.headers.get('Last-Modified',''))
  require(resp.status==200 and resp.geturl()==u,'status or URL')
  require(int(resp.headers.get('Content-Length',n))==n and n<=budget[0],'size changed')
  if r.get('etag'):require(status['etag']==r['etag'],'etag changed')
  if r.get('modified'):require(status['modified']==r['modified'],'modified')
  v=resp.read(n+1);budget[0]-=len(v)
  status.update(length=len(v),sha256=sha(v));require(len(v)==n,'body length')
  return v
def fail(name,e):
 er=dict(name=name,type=type(e).__name__,reason=str(e)[:135] if isinstance(e,(ValueError,RuntimeError,OSError)) else type(e).__name__,line=[(r.name,r.lineno) for r in traceback.extract_tb(e.__traceback__)[-4:]])
 failures.append(er);print('UNRESOLVED',er,flush=True)
def score(k,kind,ax,px,x,ay,py,y,secret=None,panel='full'):
 require(len(set(ax))==len(ax)==len(set(ay))==len(ay) and set(ax)==set(ay),'keys')
 require(len(set(px))==len(px)==len(set(py))==len(py) and set(px)==set(py),'profile identity')
 ci=sort_idx(px,'column',k);anchors=[px[i] for i in ci[:len(px)//2]]
 res=pc.check((ax,px,x),(ay,py,y),anchors,tol);m=res['position_check']
 mp=np.array(m['export_to_reference']);yes=mp>=0
 idx={a:i for i,a in enumerate(ax)};g=np.array([idx[i]for i in ay])
 columns={u:i for i,u in enumerate(px)}
 residual=np.abs(x[g][:,[columns[t]for t in py]]-y)
 n=int((residual>tol).sum())
 require(n==res['declared_exceedances'],'entry count')
 ctr=m['counts']
 row=dict(study=k,pair=kind,panel=panel,features=len(ax),columns=len(px),anchors=len(anchors),held=len(px)-len(anchors),entries=residual.size,exact_unequal=int((residual!=0).sum()),declared_over=n,declared_row_conflicts=int((residual>tol).any(1).sum()),declared_max=float(residual.max()),row_positions_changed=int((g!=np.arange(len(g))).sum()),**ctr,mapped_conflicts=res['key_conflicts_among_assigned'],tested=m['entries_tested'],held_fail=m['entries_above_tolerance'],status=res['decision'],value_status=m['status'],secret_errors=int((mp[yes]!=secret[yes]).sum()) if secret is not None else '',anchor_hash=vhash(anchors))
 dest=obs if panel in ('full','complete_keys') else controls
 dest.append(row);print(k,kind,panel,len(ax),ctr['unique'],n,m['entries_above_tolerance'],row['secret_errors'],flush=True)
 return row
def fvalue(v):
 s=v.strip().strip('"')
 if not s or s.lower() in ('nan','null','na','n/a','-','n.a.','none','.','#n/a','n.a','inf','-inf','+inf'):return math.nan
 try:return float(s)
 except ValueError:raise ValueError('nonnumeric cell outside missing codes')
def fields(l):return [x.strip('"') for x in l.rstrip('\r\n').split('\t')]
def readtable(it,sample=None):
 h=fields(next(it));require(h.count('ID_REF')==1,'missing ID_REF')
 j=h.index('ID_REF')
 if sample is not None:
  require(h.count('VALUE')==1,'missing VALUE '+str(h[:3]));cols=[sample];c=[h.index('VALUE')]
 else:
  c=[i for i,f in enumerate(h) if re.fullmatch(r'GSM[0-9]+',f)];cols=[h[i] for i in c]
  require(c and len(c)==len(set(cols)),'no GSMs or duplicates')
 rows=[];xs=[]
 for l in it:
  if l.startswith('!') or l.startswith('^'):break
  if not l.strip():continue
  t=fields(l)
  if len(t)<=max(c):raise ValueError('short input record')
  r=t[j];require(r!='' and r.strip()==r,'invalid feature ID')
  rows.append(r);xs.append([fvalue(t[q]) for q in c])
 require(len(rows)>0,'empty table')
 return rows,cols,np.asarray(xs,dtype=np.float64)
def readviews(v,mode,expected):
 a=[];s=None;found=False;sc=None
 with gzip.open(io.BytesIO(v),'rt',encoding='utf-8-sig',errors='replace') as fp:
  it=iter(fp)
  for l in it:
   if l.startswith('^SAMPLE = '):s=l.strip().split(' = ')[1]
   if l.startswith('!dataset_reference_series'):sc=l.split('=')[-1].strip()
   if l.startswith('!dataset_value_type'):meta['gds_units']=l.split('=')[-1].strip()
   if l.strip().lower()=='!'+mode+'_table_begin':
    if mode=='sample':
     require(s and re.fullmatch('GSM[0-9]+',s),'sample header');a.append(readtable(it,s))
    else:a.append(readtable(it,None))
 if mode=='sample':return stack(a,expected)
 if mode=='dataset':
  meta['gds_series']=sc
  require(sc in ('GSE11324','11324'),'GDS source mismatch or missing')
 require(len(a)==1 and len(a[0][1])==expected,'table number or columns')
 return a[0]
def stack(a,expected):
 require(len(a)==expected and a,'sample count')
 ix=a[0][0];ids=[];values=[]
 require(len(set(ix))==len(ix),'duplicate sample keys')
 for r,n,m in a:
  require(len(r)==len(ix) and set(r)==set(ix),'different sample feature sets')
  ids.extend(n)
  if r!=ix:
   t={s:i for i,s in enumerate(r)};m=m[[t[k] for k in ix]]
  values.append(m)
 require(len(set(ids))==len(ids),'duplicate sample names')
 return ix,ids,np.hstack(values)
def fingerprint(k,kind,t):
 a,p,x=t
 return dict(study=k,representation=kind,features=len(a),profiles=len(p),repeated_rows=len(a)-len(set(a)),repeated_ids=len(p)-len(set(p)),nonfinite=int((~np.isfinite(x)).sum()),ordered_key_digest=vhash(a),ordered_profile_digest=vhash(p),feature_set_digest=vhash(sorted(a)),profile_set_digest=vhash(sorted(p)))
def reconcile(k,kind,t,u):
 a,p,x=t;aa,pp,y=u
 g=dict(study=k,pair=kind,source_only=len(set(a)-set(aa)),target_only=len(set(aa)-set(a)),col_source_only=len(set(p)-set(pp)),col_target_only=len(set(pp)-set(p)))
 gate.append(g)
 require(len(a)==len(set(a)) and len(aa)==len(set(aa)) and len(set(pp))==len(pp) and len(set(p))==len(p),'duplicates')
 require(set(pp)==set(p),'profile identity mismatch')
 if set(a)!=set(aa) or not np.isfinite(x).all() or not np.isfinite(y).all():
  g['primary']='unavailable';keep={a[i] for i in np.flatnonzero(np.isfinite(x).all(1))} & {aa[i] for i in np.flatnonzero(np.isfinite(y).all(1))}
  g['complete_keys']=len(keep);require(len(keep)>0,'no complete features')
  def take(q):
   keys,n,V=q;j=[i for i,w in enumerate(keys) if w in keep];return [keys[i] for i in j],n,V[j,:]
  score(k,kind,*take(t),*take(u),panel='complete_keys')
 else:
  g['primary']='evaluated';score(k,kind,*t,*u)
def challenge(k,t):
 a,p,x=t
 rows=np.flatnonzero(np.isfinite(x).all(1));a=[a[j] for j in rows];x=x[rows]
 require(a and len(set(a))==len(a),'challenge keys')
 perm=sort_idx(a,'row',k);cols=sort_idx(p,'column',k)
 y=x[perm];keys=[a[j] for j in perm]
 score(k,'move_both',a,p,x,keys,p,y,perm,panel='constructed')
 score(k,'move_values',a,p,x,a,p,y,perm,panel='constructed')
 v=np.empty_like(x);v[:,cols]=x[:,np.roll(cols,-1)]
 score(k,'rotate_profiles',a,p,x,a,p,v,panel='constructed')
 z=x[:,cols[:len(p)//2]]
 groups={};pair=None
 for i in range(len(x)):
  s=z[i].tobytes();j=groups.setdefault(s,i)
  if j<i and not np.array_equal(x[i],x[j]):pair=(j,i);break
 if pair:
  q=np.arange(len(a));q[list(pair)]=q[list(pair[::-1])]
  score(k,'swap_tied_anchors',a,p,x,a,p,x[q],q,panel='exploratory')
 hist=collections.Counter(w.tobytes() for w in x)
 diagnostics.append(dict(study=k,n_full_pairs=sum(i*(i-1)//2 for i in hist.values()),distinct_signatures=len(hist),swap_eligible=bool(pair)))
def runGeo(k,n,extras):
 views={}
 for kind,name in [('sample','soft'),('series_matrix','matrix')]+([('dataset','gds')] if k=='GSE11324' else []):
  id=k+'-'+name if name!='gds' else 'GDS3285'
  try:
   q=readviews(get(id),kind,n);views[name]=q
   shapes.append(fingerprint(k,name,q));print('LOADED',id,len(q[0]),len(q[1]),flush=True)
  except Exception as e:fail(id,e)
 if k=='GSE29893':
  a=[]
  for t in sorted(n for n in spec if n.startswith('GSM')):
   try:
    x=get(t).decode('utf-8-sig')
    a.append(readtable(iter(x.splitlines()),t))
   except Exception as e:fail(t,e)
  try:
   views['ebi']=stack(a,n);shapes.append(fingerprint(k,'ebi',views['ebi']))
  except Exception as e:fail('EBI',e)
 for r,u in [('soft','matrix'),('soft','ebi'),('ebi','matrix'),('soft','gds')]:
  if u in views and r in views:
   try:reconcile(k,r+'_'+u,views[r],views[u])
   except Exception as e:fail(k+r+u,e)
 if 'soft' in views:
  if extras is not None:extras[k]=views['soft']
  try:challenge(k,views['soft'])
  except Exception as e:fail(k+' challenges',e)
def cross(v):
 if set(v)!=set(('GSE26459','GSE11324')):return
 a,p,x=v['GSE11324'];aa,pp,y=v['GSE26459']
 require(set(a)==set(aa) and len(aa)==len(set(aa)) and len(a)==len(set(a)) and not set(p)&set(pp),'wrong-study feature precondition')
 cols=sort_idx(pp,'column','GSE26459')[:len(p)];order=sort_idx(p,'column','GSE11324')
 require(np.isfinite(x).all() and np.isfinite(y[:,cols]).all(),'incomplete wrong-study pair')
 ids=[p[i] for i in order]
 score('GSE11324','wrong_study',a,ids,x[:,order],aa,ids,y[:,cols],panel='constructed')
def main():
 global meta,pc,ledger,gate,obs,controls,diagnostics,failures,used,spec,root,budget,shapes
 ledger=[];gate=[];obs=[];controls=[];diagnostics=[];failures=[];shapes=[];used=set()
 folder=Path(__file__).resolve().parent
 base=Path(sys.argv[1]);tag=sys.argv[2];root=base/tag
 require(__debug__ and tag in ['A','B','C','test'],'arguments: new_output_root A|B|C|test')
 if (folder/'inputs').exists():
  inp=folder/'inputs';kit=folder/'companion';doc=inp/'protocol.md'
 else:
  inp=base/'feasibility';kit=base.parent/'sd_stratified__2026-12-19__v05/reviewer02/companion'
  doc=Path('docs')/base.name/'protocol.md'
 pin(doc,anchor_hash);spec=sources(inp)
 H={j:sha((kit/j).read_bytes()) for j in ('identify.py','match_rows.py','paired_check.py')}
 require(list(H.values())==['f61571c22189d92980d9e3cc9f516976ad2c292b5fe1e65089b367944c7a882d','1e1e1c7de719d2d8be499eb53e67d3ab78014d3cbb7d7bcb06b71c99fc869784','08528b1fb8726688f35cb3f91db714c7d94b11ce5e31284e3ea85fcc3b9794f1'],'matcher version')
 sys.path.insert(0,str(kit))
 import paired_check as pc
 root.mkdir(exist_ok=False,parents=True)
 cap={'A':11000000,'B':46869850,'C':38043297,'test':0}[tag]
 budget=[cap]
 meta=dict(utc=utc(),schema='EXT.1',plan=anchor_hash,cap=cap,mode=tag,python=sys.version,os=platform.platform(),np=np.__version__,code=sha(Path(__file__).read_bytes()),frozen=H,tolerance=tol)
 print('START',tag,utc(),cap,flush=True)
 try:
  if tag=='test':
   ids=['GSM'+str(i) for i in range(10,14)];h='ID_REF\t'+'\t'.join(ids)+'\n'
   a=gzip.compress(('!series_matrix_table_begin\n'+h+'a\t1\t2\t3\t4\nb\t4\t3\t2\t1\nc\t0\t0\t0\t0\n!series_matrix_table_end\n').encode())
   x=readviews(a,'series_matrix',4);reconcile('SYNTHETIC','fake',x,x);challenge('SYNTHETIC',x)
   require(obs[0]['declared_over']==0 and controls[1]['declared_over']>0,'test')
  if tag=='A':
   for k,n in [('GSE29893',12),('GSE3431',36)]:runGeo(k,n,None)
  if tag=='B':
   E={}
   for k,n in [('GSE11324',12),('GSE26459',24)]:runGeo(k,n,E)
   cross(E)
  if tag=='C':raise ValueError('use separate sparse adapter')
 except Exception as e:fail('overall',e)
 finally:
  for f,r in [('sources',ledger),('checks',obs),('challenges',controls),('features',shapes),('gates',gate),('identifiability',diagnostics)]:table(f+'.tsv',r)
  meta.update(finish=utc(),errors=failures,body_bytes=cap-budget[0],requests=len(ledger),checks=len(obs),challenges=len(controls),retained_raw=False)
  print('FINISH',meta['body_bytes'],len(failures),len(ledger),len(obs),flush=True);dump('run.json',meta)
if __name__=='__main__':main()
