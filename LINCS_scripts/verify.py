"""Verify this review copy offline. No network calls, no expression matrices."""
import hashlib,sys,csv,subprocess,io,tempfile,zipfile,collections,shutil,math,json
from pathlib import Path
assert __debug__, 'Do not run with -O'
root=Path(__file__).resolve().parent
S=root/'stratified'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def tab(p):return list(csv.DictReader(io.StringIO(p.read_text(encoding='utf-8-sig')),delimiter='\t'))
def run(*a):
 r=subprocess.run([sys.executable,'-I','-B','-X','utf8',*map(str,a)],capture_output=True,encoding='utf8')
 if r.returncode:raise RuntimeError(r.stdout[-500:]+r.stderr[-950:])
 return r.stdout
for item in (root/'SHA256SUMS.txt').read_text(encoding='utf8').splitlines():
 h,n=item.split('  ',1);x=root/n
 assert root in x.resolve().parents and sha(x)==h,n
print('SHA-256 manifest OK')
F=tab(S/'live/files.tsv');P=tab(S/'live/profiles.tsv')
A=[a for a in P if a['verdict']=='integer_only']
R=tab(S/'live/rotated.tsv')
meta=json.loads((S/'live/result.json').read_bytes())
assert meta['code']==sha(S/'audit60.py')
assert sum(int(x['received']) for x in tab(S/'live/requests.tsv'))==34130354
assert len(F)==len(set(a['batch'] for a in F))==60 and len(A)==171 and len(P)==174
assert collections.Counter(t['status'] for t in F)=={'incomplete':1,'integer_only':59}
assert all(t['key']=='R024' and not int(t['finite']) and t['reason']=='absent_source_id' for t in P if t not in A)
assert {w['query'] for w in R}=={w['other'] for w in R}=={w['profile'] for w in A}
assert len(R)==171 and all(x['verdict']=='neither' and x['query']!=x['other'] for x in R)
for k,n in [('n',2108088),('fail_displayed',2108012),('fail_integer',0),('tight_integer',0),('map_n',2107746),('map_fail',0)]:
 assert sum(int(x[k]) for x in A)==n==meta['results'][k]
assert max(float(t['map_max']) for t in A)<1.78e-15
assert len({u['source_hash'] for u in A})==171 and len({u['sha256'] for u in F})==60
assert all(x['key']!='R024' for x in A)
print(run(S/'reconstruct.py').strip())
with tempfile.TemporaryDirectory() as t:
 w=Path(t)
 with zipfile.ZipFile(root/'initial/SourceTables.zip') as z:
  assert z.testzip() is None
  assert z.read('supplement/Row_matching/positions.csv')==(S/'inputs/positions.csv').read_bytes()
  for member in z.namelist():
   if not w in (w/member).resolve().parents:raise ValueError('Unsafe archive path')
  z.extractall(w)
 old=w/'reproduction/scripts'
 def prior(name):return list(csv.DictReader(io.StringIO((w/'reproduction/outputs'/name).read_text(encoding='utf-8-sig'))))
 earlier=set(k['profile'] for a0 in ('S04_columns.csv','S06_historical.csv') for k in prior(a0))
 assert not earlier.intersection(x['profile'] for x in P)
 assert not {x['sha256'] for x in F}.intersection(x['sha256'] for x in prior('S02_files.csv') if x['role']=='control')
 print('No overlap of profile IDs with initial columns or earlier comparison. No repeated digest among new source vectors.')
 print(run(old/'run_all.py','--out',w/'replay').strip()[-230:])
 for script in ('check_identification','check_blocks','check_scores','check_extensions'):
  run(old/(script+'.py'))
 print('Historical aggregate table and ledger replay OK')
 shutil.copytree(S/'live',w/'live')
 run(S/'summarise_release.py',w)
 for name in ('weights.tsv','strata.tsv'):
  a=tab(w/'checked_estimates'/name);b=tab(S/'checked_estimates'/name)
  assert len(a)==len(b)
  for row,orig in zip(a,b):
   for k,v in row.items():
    if v!=orig[k]:assert abs(float(v)-float(orig[k]))<1e-12
 print('New stratum summaries and estimates OK')
 if '--with-numpy' in sys.argv:
  data=run(root/'companion/test_paired02.py')
  assert data.splitlines()==(root/'companion/synthetic.tsv').read_text(encoding='utf-8').splitlines()
  run(old/'test_interface.py')
  print('Historical interface tests and nine new synthetic checks OK')
print('PASS | 59/60 files | 171/174 profiles | 2,107,746 transferred entries | aggregate verification only')
