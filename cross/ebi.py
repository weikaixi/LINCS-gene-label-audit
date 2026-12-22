from pathlib import Path
import sys,hashlib
folder=Path(__file__).resolve().parent
src=folder/'geo.py'
assert hashlib.sha256(src.read_bytes()).hexdigest()=='371b1933e73108520adc2a4608ce8881ccc757193fa5c34e832a451449e17297'
sys.path.insert(0,str(folder))
import geo as g
assert sys.argv[2]=='A2'
original=g.readtable
def parse(x,sample=None):
 h=next(x)
 if not h.endswith('\n') and h.strip()=='Reporter Identifier\tVALUE' and sample is not None:h='ID_REF\tVALUE'
 import itertools
 return original(itertools.chain([h],x),sample)
def rmain():
 s=Path(sys.argv[1]);ip=folder/'inputs' if (folder/'inputs').exists() else s/'A'
 path=ip/'sources.tsv'
 led=g.tab(g.pin(path,'fe2a0c7402968d9d75f4104f191c1638d541bd106acb10d7dbf17906473919a3'))
 ref={r['name']:r['sha256'] for r in led}
 get0=g.get
 def get1(i):
  b=get0(i);g.require(g.sha(b)==ref[i],'repeat hash');return b
 g.readtable=parse;g.get=get1
 g.root=s/'A2';g.root.mkdir();g.budget=[4660000]
 g.ledger=[];g.gate=[];g.obs=[];g.controls=[];g.diagnostics=[];g.failures=[];g.shapes=[];g.used=set()
 inputs=folder/'inputs'
 if not inputs.exists():
  kit=s.parent/'sd_stratified__2026-12-19__v05/reviewer02/companion'
  inputs=s/'feasibility';doc=Path('docs')/s.name
 else:kit=folder/'companion';doc=inputs
 sys.path.insert(0,str(kit))
 import paired_check
 g.pc=paired_check;g.spec=g.sources(inputs)
 g.pin(doc/'protocol.md',g.anchor_hash)
 g.meta=dict(utc=g.utc(),schema='EXT.1A',parent=g.sha(src.read_bytes()),code=g.sha(Path(__file__).read_bytes()),amendment=g.sha((doc/'amendment.md').read_bytes()),kit={n:g.sha((kit/n).read_bytes())for n in ('paired_check.py','match_rows.py','identify.py')},np=g.np.__version__,python=sys.version,raw=False)
 try:g.runGeo('GSE29893',12,None)
 finally:
  for f,r in [('sources',g.ledger),('checks',g.obs),('challenges',g.controls),('features',g.shapes),('gates',g.gate),('identifiability',g.diagnostics)]:g.table(f+'.tsv',r)
  g.meta.update(finish=g.utc(),errors=g.failures,body_bytes=4660000-g.budget[0],requests=len(g.ledger),checks=len(g.obs))
  print(g.meta['body_bytes'],len(g.failures),len(g.ledger),len(g.obs));g.dump('run.json',g.meta)
rmain()
