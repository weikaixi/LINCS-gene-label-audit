"""SD.X60.v1.0, public cell-line file audit. No raw-data output."""
import csv,io,gzip,sys,datetime,platform,time,re,json,hashlib,collections,math,zipfile,traceback,os
from pathlib import Path
import numpy as np
import h5py, requests
from concurrent.futures import ThreadPoolExecutor
def sha(x):return hashlib.sha256(x).hexdigest()
def utc():return datetime.datetime.now(datetime.timezone.utc).isoformat()
def require(cond,m):
 if not cond: raise ValueError(m)
def pinned(p,hash0):
 x=p.read_bytes()
 require(sha(x)==hash0,'input hash '+p.name)
 return x
def tab(x,sep='\t'):
 return list(csv.DictReader(io.StringIO(x.decode('utf-8-sig')),delimiter=sep))
def save(name,x):
 with (out/name).open('x',encoding='utf-8') as f:json.dump(x,f,indent=2,ensure_ascii=False)
def table(name,rows):
 with (out/name).open('x',encoding='utf-8',newline='') as f:
  w=csv.DictWriter(f,fieldnames=list(dict.fromkeys(k for r in rows for k in r)),delimiter='\t',lineterminator='\n');w.writeheader();w.writerows(rows)
def log(*msg):
 t=' '.join(map(str,(utc(),)+msg));print(t,flush=True)
 with (out/'progress.txt').open('a',encoding='utf-8') as f:f.write(t+'\n')
def inputs():
 files=Path(__file__).parent/'inputs'
 # The review layout uses a separate inputs folder. Internal analysis uses versioned files.
 if files.exists():
  ca,ha,st,gi,po,dc=[(files/n).read_bytes() for n in ('candidate_urls.tsv','access_only.tsv','sampling_frame.tsv','geneinfo_beta.txt','positions.csv','execution.md')]
 else:
  fr=Path('outputs/ko_full_library__2026-12-19__v01')
  ca=(fr/'sd_scope/candidate_urls.tsv').read_bytes();ha=(fr/'sd_access/access_only.tsv').read_bytes()
  st=(fr/'sd_scope/sampling_frame.tsv').read_bytes()
  gi=Path('outputs/public_external_perturbation_sources__2026-12-15__v27/geneinfo_beta.txt').read_bytes()
  with zipfile.ZipFile('outputs/breast_review__2026-12-18__v01/LINCS_replay/SourceTables.zip') as f:po=f.read('supplement/Row_matching/positions.csv')
  dc=Path('docs/sd_stratified__2026-12-19__v05/execution.md').read_bytes()
 h=[sha(x) for x in [ca,ha,st,gi,po,dc]]
 require(h==['22bd08cf8284899e64c95ab772bc462944749009c2816c0d904557e97a2c13c3','b2bc5978d1fade3bd0b770bf1cdf55decac34899687e8386186958730ab74f73','d5afa703d5290571d79f21b3904fa4320d232068911882f735ace1d6fa483f98','e739d06bad42ff9285c00b778e65d8999425062a3375cc7e7cdab0e7154490b5','e3ee1d9aa0f82aff3aa34b8f62abfe1394b8a459a16e76c4e63a0fe8ca64e9c0','baa1cc6e7eee124e8af954fcb74932c3d8ed5cc979a8a9fe7170445218b39eae'],'input hash')
 fr=tab(st);Q=tab(ca);hdr={r['batch']:r for r in tab(ha)}
 require(len(Q)==len(hdr)==len({r['batch'] for r in Q})==len({r['address'] for r in Q})==60,'frame')
 for i,r in enumerate(Q):
  t=hdr[r['batch']];require(sha(r['address'].encode())==t['url_sha256'] and t['status']=='200' and r['stratum']==t['stratum'],'frame join')
  require(r['address'].startswith('https://lincs-dcic.s3.amazonaws.com/LINCS-data-2020/L1000/ctl/'),'origin')
  r.update(key='R%03d'%(i+1),etag=t['etag'],length=int(t['bytes']))
 require(sum(q['length'] for q in Q)==16428724,'declared transfer')
 g=tab(gi);sym={r['gene_id']:r['gene_symbol'] for r in g}
 pos=tab(po,',');mapping=np.array([int(r['control_source']) for r in pos])
 require([int(r['zero_based_export']) for r in pos]==list(range(N)) and len(set(mapping))==12327 and np.flatnonzero(mapping<0).tolist()==[1651,10329],'frozen map')
 meta.update(inputs=dict(zip(['candidate','headers','frame','geneinfo','map','protocol'],h)))
 return Q,fr,sym,mapping
N=12328
url='https://s3.amazonaws.com/macchiato.clue.io/builds/LINCS2020/level3/level3_beta_ctl_n188708x12328.gctx'
etag='"f0e3acd36fa6a60df00200bb7b757226-1184"'
size=18611750206
tol=1e-5
history=[]
def transfer(u,e,sz,tag,start=None,n=None):
 require(live,'offline')
 hdr={'User-Agent':'DataReuseAudit/1.0','Accept-Encoding':'identity','If-Match':e}
 rec={'id':tag,'url':u,'etag_expected':e,'start':start,'n':sz if n is None else n,'utc':utc()}
 if start is not None:
  require(0<n<=2**20 and 0<=start and start+n<=sz,'range bounds')
  hdr['Range']=f'bytes={start}-{start+n-1}'
 try:
  with requests.get(u,headers=hdr,timeout=(22,75),allow_redirects=False,stream=True) as f:
   rec.update(http=f.status_code,observed_etag=f.headers.get('ETag'))
   require(f.status_code==(206 if start is not None else 200) and f.headers.get('ETag')==e,'version or status mismatch')
   require(int(f.headers['Content-Length'])==rec['n'] and f.headers.get('Content-Encoding','identity')=='identity','response format/size')
   if start is not None:require(f.headers.get('Content-Range')==f'bytes {start}-{start+n-1}/{sz}','invalid range')
   b=f.raw.read(rec['n']+1,decode_content=False)
   rec.update(received=len(b),sha256=sha(b))
   require(len(b)==rec['n'],'response incomplete')
   return b
 except Exception as x:
  rec['failure']=type(x).__name__
  raise
 finally:history.append(rec)
class AxisReader(io.RawIOBase):
 def __init__(self):self.off=0;self.blocks={}
 def tell(self):return self.off
 def writable(self):return False
 def readable(self):return True
 def seekable(self):return True
 def seek(self,offset,whence=0):
  self.off=[0,self.off,size][whence]+offset
  require(0<=self.off<=size,'seek range');return self.off
 def readinto(self,b):
  data=self.read(len(b));b[:len(data)]=data;return len(data)
 def read(self,n=-1):
  require(n>=0 and n<=16000000,'metadata read issue')
  end=min(size,self.off+n);buf=bytearray()
  while self.off<end:
   beg=self.off//131072*131072
   if beg not in self.blocks:
    require(len(self.blocks)<90,'metadata ceiling')
    self.blocks[beg]=transfer(url,etag,size,'GCTX_HEADERS',beg,min(131072,size-beg))
   step=min(beg+len(self.blocks[beg]),end)-self.off
   require(step>0,'empty read')
   buf.extend(self.blocks[beg][self.off-beg:self.off-beg+step]);self.off+=step
  return bytes(buf)
def axes(sym):
 with h5py.File(AxisReader(),'r',driver='fileobj') as f:
  rid=list(map(str,f['0/META/ROW/id'][:].astype(str)))
  cid=list(map(str,f['0/META/COL/id'][:].astype(str)))
  a=f['0/DATA/0/matrix'];offset=a.id.get_offset();dtype=a.dtype
  require(a.shape==(len(cid),len(rid))==(188708,N) and dtype.str=='<f8' and a.chunks is None and not a.compression and offset is not None,'source layout')
  require(len(set(cid))==len(cid) and len(set(rid))==N and all(str(int(i))==i for i in rid),'ID issue')
  require(rid==sorted(rid),'release ordering')
 labels=[sym[x] for x in rid]
 order=np.argsort(np.asarray(rid,dtype=np.int64))
 meta.update(offset=int(offset),dtype=dtype.str,source_url=url,etag=etag,source_size=size,axis_hash_lf_noeol={k:sha('\n'.join(x).encode()) for k,x in [('rid',rid),('cid',cid),('labels',labels)]})
 return rid,dict(zip(cid,range(len(cid)))),labels,order,int(offset)
def parse(blob):
 with gzip.GzipFile(fileobj=io.BytesIO(blob)) as z:data=z.read(16*1024**2+1)
 require(len(data)<=16*1024**2,'expanded length')
 rs=list(csv.reader(io.StringIO(data.decode('utf-8-sig')),delimiter='\t'))
 head,rs=rs[0],rs[1:]
 require(len(rs)==N and len(head)>1 and head[0]=='symbol' and all(len(r)==len(head) for r in rs),'table format')
 ids=head[1:]
 require(len(set(ids))==len(ids) and all(ids),'duplicate IDs')
 X=np.array([[float(x) if x.strip() else np.nan for x in r[1:]] for r in rs],float)
 return ids,[r[0] for r in rs],X
def verdict(m1,m2):
 return ('both' if m1 else 'integer_only') if m2 else ('displayed_only' if m1 else 'neither')
def classify(c):
 s=set(c)
 if len(s)==0 or 'incomplete' in s:return 'incomplete'
 if len(s)>1:return 'mixed'
 return list(s)[0]
def compare(x,v,order,mp):
 y=v[order];a=np.abs(x-v);b=np.abs(x-y)
 k=mp>=0;d=np.abs(x[k]-v[mp[k]])
 return dict(n=len(x),verdict=verdict(a.max()<=tol,b.max()<=tol),max_displayed=float(a.max()),max_integer=float(b.max()),fail_displayed=int((a>tol).sum()),fail_integer=int((b>tol).sum()),tight_integer=int((b>1e-10).sum()),map_n=len(d),map_fail=int((d>tol).sum()),map_max=float(d.max()),sorted_max=float(np.abs(np.sort(v)-np.sort(x)).max()))
def scalar(blob,raws,rid,labels):
 # Separate TSV parser, scalar comparator and integer-ID order, never using numpy order.
 import struct
 lines=gzip.decompress(blob).decode('utf-8-sig').splitlines()
 headers=lines[0].split('\t')[1:]
 body=[row.split('\t') for row in lines[1:]]
 require([r[0] for r in body]==labels,'scalar labels')
 ans={}
 for k,t in enumerate(headers):
  if t not in raws:continue
  x=[float(r[k+1]) for r in body];v=struct.unpack('<'+str(N)+'d',raws[t])
  by_id={int(i):val for i,val in zip(rid,v)}
  ea=[abs(i-j) for i,j in zip(x,v)];eb=[abs(i-by_id[q]) for i,q in zip(x,sorted(by_id))]
  ans[t]=(sum(a>tol for a in ea),sum(a>tol for a in eb),max(ea),max(eb))
 return ans
def selftest():
 v=np.array([1.,2.,3.,4.]);o=np.array([0,2,1,3]);m=np.array([0,2,1,-1])
 require(compare(v,v,o,m)['verdict']=='displayed_only','displayed')
 require(compare(v[o],v,o,m)['verdict']=='integer_only','integer')
 require(compare(v+10,v,o,m)['verdict']=='neither','neither')
 require(compare(v*0,v*0,o,m)['verdict']=='both','ties')
 require(classify(['integer_only','incomplete'])=='incomplete' and classify(['integer_only','displayed_only'])=='mixed','file aggregation')
 require(compare(v[o],v,o,m)['map_n']==3,'frozen mask')
 return 'PASS'

def load_export(r):
 try:return transfer(r['address'],r['etag'],r['length'],r['key']),None
 except Exception as x:return None,type(x).__name__
def get_ref(t):
 i=cpos[t];start=offset+i*N*8
 try:return transfer(url,etag,size,'ref_'+str(i),start,N*8),None
 except Exception as x:return None,type(x).__name__
def evaluate():
 meta['transfer_begin']=utc()
 log('READ',len(Q),'exports')
 with ThreadPoolExecutor(max_workers=4) as pool:X=list(pool.map(load_export,Q))
 blobs={};D={};req=set();F=[];perfile={};P=[];cols={};St={}
 for r,(blob,err) in zip(Q,X):
  key=r['key'];item={k:r[k] for k in ('key','stratum','rank','batch','raw_label','batch_size','address_weight')}
  item.update(status='incomplete',reason=err or '',columns=0,complete=0)
  F.append(item)
  if err:continue
  blobs[key]=blob;item.update(sha256=sha(blob),bytes=len(blob))
  try:names,orig,data=parse(blob)
  except Exception as exc:item['reason']='parse_'+type(exc).__name__;continue
  item.update(columns=len(names),correct_labels=int(orig==labels))
  D[key]=(names,orig,data)
  if orig!=labels:item['reason']='label_mismatch'
  for j,t in enumerate(names):
   c=dict(key=key,profile=t,verdict='incomplete',reason='',finite=int(np.isfinite(data[:,j]).sum()))
   P.append(c)
   if t in cols:St[t]=1
   cols[t]=(key,j,c)
   if t not in cpos:c['reason']='absent_source_id'
   elif orig!=labels:c['reason']='label_mismatch'
   elif not np.isfinite(data[:,j]).all():c['reason']='nonfinite'
   else:req.add(t)
 log('exports parsed',len(D),'columns',len(P),'reference requests',len(req),'duplicate labels across files',len(St))
 T=sorted(req)
 with ThreadPoolExecutor(max_workers=4) as pool:L=list(pool.map(get_ref,T))
 source={t:r for t,(r,e) in zip(T,L) if r is not None}
 log('reference vectors',len(source))
 for c in P:
  t=c['profile'];k=c['key']
  if c['reason']:continue
  if t not in source:c['reason']='source_read';continue
  v=np.frombuffer(source[t],dtype='<f8')
  if not np.isfinite(v).all():c['reason']='invalid_source';continue
  ids,_,arr=D[k];x=arr[:,ids.index(t)]
  c.update(source_index=cpos[t],source_hash=sha(source[t]),**compare(x,v,order,mp))
 for r in F:
  k=r['key'];W=[x for x in P if x['key']==k]
  r.update(complete=sum(w['verdict']!='incomplete' for w in W),status=classify([w['verdict'] for w in W]))
  if not r['reason']:r['reason']=','.join(sorted({w['reason'] for w in W if w['reason']}))
  if k not in D or r['correct_labels']!=1:continue
  subset={w['profile']:source[w['profile']] for w in W if w['verdict']!='incomplete'}
  try:
   independent=scalar(blobs[k],subset,rid,labels)
   for w in W:
    if w['verdict']=='incomplete':continue
    w['scalar_ok']=int(tuple(w[v] for v in ('fail_displayed','fail_integer','max_displayed','max_integer'))==independent[w['profile']])
  except Exception as exc:r['scalar_exception']=type(exc).__name__
 table('profiles.tsv',P);table('files.tsv',F)
 require(all(q.get('scalar_ok')==1 for q in P if q['verdict']!='incomplete'),'scalar disagreement')
 complete=[q for q in P if q['verdict']!='incomplete']
 A=sorted(set(w['profile'] for w in complete))
 rotate=[]
 for i,t in enumerate(A):
  v=A[(i+1)%len(A)];k,j,_=cols[t];x=D[k][2][:,j]
  a=compare(x,np.frombuffer(source[v],dtype='<f8'),order,mp)
  rotate.append(dict(query=t,other=v,verdict=a['verdict'],max_displayed=a['max_displayed'],max_integer=a['max_integer']))
 table('rotated.tsv',rotate)
 if len(A)>1:
  XI=np.stack([D[cols[t][0]][2][:,cols[t][1]] for t in A])
  VI=np.stack([np.frombuffer(source[t],dtype='<f8') for t in A])
  keep=(XI.std(1)>0)&(VI.std(1)>0)
  meta['correlation_diagnostic']=dict(nonconstant=int(keep.sum()),max_delta=float(np.max(np.abs(np.corrcoef(XI[keep])-np.corrcoef(VI[keep])))) if keep.sum()>1 else None)
 z=dict(classes=collections.Counter(w['status'] for w in F),columns=len(P),complete=len(complete),unique_full=len(A),cross_duplicates=len(St),states=collections.Counter(v['verdict'] for v in P),reasons=collections.Counter(v['reason'] for v in P),rotated=collections.Counter(w['verdict'] for w in rotate))
 if complete:
  for k in ('fail_displayed','fail_integer','tight_integer','map_n','map_fail','n'):z[k]=sum(v[k] for v in complete)
  for k in ('max_integer','max_displayed','map_max','sorted_max'):z[k]=max(v[k] for v in complete)
 log('STOP',z)
 meta.update(results=z,state='COMPLETE_WITH_RECORDED_COVERAGE',end=utc(),request_body_bytes=sum(t.get('received',0) for t in history),no_raw_saved=True)
 save('result.json',meta)
def run():
 global rid,cpos,labels,order,offset
 log('testing pinned metadata',meta['code'])
 meta['self_test']=selftest()
 rid,cpos,labels,order,offset=axes(sym)
 meta.update(n_genes=len(labels),n_profiles=len(cpos),map_agreement=int((mp[mp>=0]==order[mp>=0]).sum()),label_unique=len(set(labels)))
 log('axes',len(rid),len(cpos),'stored at',offset,'historical map agreement',meta['map_agreement'])
 save('input_checks.json',meta)
 if '--axes' in sys.argv:return
 evaluate()
if __name__=='__main__':
 require(len(sys.argv)==3 and sys.argv[2] in ['--live','--axes','--test'],'arguments: new_output --live | --axes | --test')
 out=Path(sys.argv[1]);out.mkdir(parents=True,exist_ok=False)
 live=sys.argv[2]!='--test'
 meta=dict(schema='SD.X60.v1.0',utc=utc(),purpose='public cell-line data quality audit, locked 60-file set',python=sys.version,os=platform.platform(),h5py=h5py.__version__,hdf5=h5py.version.hdf5_version,numpy=np.__version__,requests=requests.__version__,code=sha(Path(__file__).read_bytes()),parameters=dict(mode=sys.argv[2],relative_tolerance=0,absolute_tolerance=tol,frozen_map=12326))
 try:
  Q,frame,sym,mp=inputs()
  if live:run()
  else:
   meta['offline']=selftest()
   fake=gzip.compress(('symbol\tfake\n'+''.join('A\t2.2\n' for i in range(N))).encode())
   assert parse(fake)[2].shape==(N,1)
   assert scalar(fake,{'fake':np.full(N,2.2,dtype='<f8').tobytes()},list(map(str,range(N))),['A']*N)['fake']==(0,0,0.,0.)
   assert all(int(x['chosen'])==sum(t['stratum']==x['stratum'] for t in Q) for x in frame)
   save('offline.json',meta)
   log('SYNTHETIC AND LOCAL PRECHECKS PASS',len(Q))
 except Exception as exc:
  save('exception.json',dict(utc=utc(),error=type(exc).__name__,reason=str(exc)[:155],at=[(v.name,v.lineno) for v in traceback.extract_tb(exc.__traceback__)]))
  raise
 finally:
  if history:table('requests.tsv',history)
