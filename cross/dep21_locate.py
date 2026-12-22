"""Documented DepMap release comparison. Expression identifiers and locator feasibility, no storage of matrix rows."""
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
g.pc=pc;g.root=s/'E0';g.root.mkdir();g.ledger=[];g.gate=[];g.obs=[];g.controls=[];g.diagnostics=[];g.failures=[];g.shapes=[]
meta=dict(utc=g.utc(),schema='EXT.3',code=g.sha(Path(__file__).read_bytes()),adapter=g.sha((folder/'geo.py').read_bytes()),np=np.__version__,python=sys.version,raw=False)
g.pin(doc/'external_pair.md','2daac95fdfd0b58ea385955ab9b7ef0501e9324c142eb9dd7a628015a8da2087')
ss=json.loads(g.pin(ip/'dep21.json','3c8f191cdbbeb7acf20976760c3f3d8d7b7af75577f36dc515c301bfff72c99e'))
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

def choose(k):
 a=[f for f in ss[k]['files'] if f['name']=='CCLE_expression_proteincoding_genes_expected_count.csv']
 g.require(len(a)==1,'one table');return a[0]
def finish():
 for kind,values in [('sources',g.ledger),('checks',g.obs),('features',g.shapes),('pairs',g.gate)]:g.table(kind+'.tsv',values)
 meta.update(end=g.utc(),body_bytes=sum(r.get('length',0) for r in g.ledger),errors=g.failures)
 g.dump('run.json',meta)
try:
 for key in ss:
  f=choose(key)
  for i in range(6):
   t=take(f,445000 if i==0 else 165000,(f['size']*i)//6)
   z=t.split(b'\n')
   h=next(csv.reader([z[0].decode('utf-8-sig')])) if i==0 else []
   ids=[u.split(b',')[0].decode().strip('"') for u in z[1:-1]]
   out=dict(version=key,index=i,n=len(ids),ids=','.join(ids),header_width=len(h),width=','.join(str(len(v.split(b',')))for v in z[1:-1]),header_hash=g.vhash(h) if i==0 else '')
   print(out);g.shapes.append(out)
finally:finish()