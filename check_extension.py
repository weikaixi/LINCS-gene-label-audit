"""Verify manifests and the arithmetic of aggregate claims. No downloads."""
from pathlib import Path
import csv,sys,json,hashlib,zipfile,subprocess,tempfile
r=Path(__file__).resolve().parent
def sha(x):return hashlib.sha256(x).hexdigest()
def tab(z,n='checks'):return list(csv.DictReader((r/'cross/observed'/z/(n+'.tsv')).open(encoding='utf-8'),delimiter='\t'))
def obj(z):return json.loads((r/'cross/observed'/z/'run.json').read_text(encoding='utf-8'))
assert __debug__
pairs=[t.split('  ',1)for t in (r/'SHA256SUMS.txt').read_text().splitlines()]
assert len(pairs)==len(set(f for h,f in pairs))
for h,f in pairs:
 assert (r/f).is_file() and sha((r/f).read_bytes())==h,f
print('verified files',len(pairs))
code=dict(A='geo',A2='ebi',D='depmap',D2='depmap_tail',F='mcf7',F2='specificity',G='baselines',G2='coverage')
for z,s in code.items():
 m=obj(z);assert m['code']==sha((r/'cross'/(s+'.py')).read_bytes())
 assert m['body_bytes']==sum(int(row['length'])for row in tab(z,'sources'))
 if z not in ['A','D','D2']:assert not m['errors']
assert len(obj('D')['errors'])==3 and len(obj('D2')['errors'])==2
for i in ('A','A2'):
 assert all(t['declared_over']==t['exact_unequal']==t['held_fail']=='0'for t in tab(i))
assert len(tab('A'))==2 and len(tab('A2'))==3
A=tab('A');assert sum(int(t['entries'])for t in A)==492636
assert sum(int(t['tested'])for t in A)==245220
assert sum(int(t['features'])-int(t['unique'])for t in A)==183
assert set((t['name'],t['sha256'])for t in tab('A2','sources')) <= set((t['name'],t['sha256'])for t in tab('A','sources'))
for t in tab('A','challenges'):
 if t['pair']=='swap_tied_anchors':
  assert t['tested']=='77190' and t['held_fail']=='0' and t['declared_over']=='2'
 if t['pair']=='move_both':assert t['declared_over']==t['secret_errors']=='0'
 if t['pair']=='move_values':assert t['secret_errors']=='0' and int(t['declared_over'])>0
 if t['pair']=='rotate_profiles':assert t['unique']=='0' and int(t['declared_over'])>0
d={t['file_id']:t for t in tab('D','sources')};assert d['25494425']['sha256']==d['25797014']['sha256']
t,=tab('D2','pairs');assert int(t['shared_cells'])*int(t['shared_unique_features'])==int(t['n_complete'])+int(t['nonfinite'])==3072 and t['log2_over']=='0' and t['over']=='2848'
assert set((a['id'],a['sha256']) for a in tab('F','sources'))<=set((a['id'],a['sha256']) for a in tab('F2','sources'))
for q,n,e in [('all',12021,(.699,-.003)),('landmarks',958,(.634,.006))]:
 T=[t for t in tab('F')if t['scope']==q];assert len(T)==10
 for t in T:assert int(t['matched'])==n and abs(float(t['source'])-float(t['displayed'])-float(t['delta']))<1e-12 and float(t['delta'])>0
 a,b=map(float,(T[0]['source'],T[0]['displayed']));assert (round(a,3),round(b,3))==e
 alt=[t for t in tab('F2') if t['scope']==q]
 assert len(alt)==5 and sum(float(t['source'])>a for t in alt)==(2 if q=='all' else 0)
 assert any(t['key']=='R025' and float(t['source'])==a and float(t['displayed'])==b for t in alt)
 print(q,n,'delta bounds',min(float(t['delta']) for t in T[1:]),max(float(t['delta']) for t in T[1:]))
L={t['rule']:t for t in tab('G') if t['design']=='prior_files'}
assert (L['exact']['assigned'],L['interval']['entries'],L['declared']['held_over'])==('7344','86296','86293')
assert all(L[i]['assigned']=='12328' and L[i]['held_over']=='0' for i in ('integer','round5','interval'))
for m in ('interval','round5'):
 X=[t for t in tab('G2') if t['rule']==m]
 assert len(X)==6 and all(t['integer_disagree']==t['held_over']=='0' and t['pair_assigned']=='2' and t['assigned']=='12328'for t in X)
 assert sum(int(t['entries'])for t in X if t['held_file']!='six')==12328*13
assert obj('G2')['n_separated']==13

def verify_depmap():
 e=obj('E'); c=obj('E_check')
 assert e['body_bytes']==312367100 and e['mode']==c['mode']=='live'
 assert e['errors']==c['errors']==[] and not c['partial'] and not c['retained_rows']
 assert e['code']==c['primary']==sha((r/'cross/dep21.py').read_bytes())
 assert c['code']==sha((r/'cross/external_check.py').read_bytes())
 assert c['protocol']==sha((r/'cross/inputs/full_pair_checks.md').read_bytes())
 assert obj('E0')['code']==sha((r/'cross/dep21_locate.py').read_bytes())
 assert len(c['agreement'])==14 and all(c['agreement'].values())
 assert c['nominated_present']==2 and c['shared_rows']==1370 and c['dropped']==0 and c['common_features']==c['usable']==19101
 assert c['matching_at_anchor_hash']==c['matching_at_full_hash']==c['reversed_same']==1369 and c['fingerprint_not_equal_to_matcher']==0
 assert c['negative_anchor_assigned']==2 and c['negative_hashed_assigned']==0
 ref=json.loads((r/'cross/literature/metadata.json').read_text(encoding='utf-8'))
 a=tab('E','sources');assert len(a)==len(c['sources'])==2
 assert [int(t['length'])for t in a]==[156290462,156076638]
 for i,item in enumerate(a):
  other=c['sources'][i];md=ref[i]['selected'][0]
  assert item['release']==ref[i]['doi'] and md['id']==other['file_id']
  assert item['sha256']==other['sha256'] and item['reported_md5']==item['md5']==md['computed_md5']==other['md5']
  assert int(item['length'])==md['size']==other['received']
 features=tab('E','features')
 assert [int(z['nrows'])for z in features]==[1379,1377] and all(int(z['columns'])==19177 and z['na']=='0'for z in features)
 for m,n,k,v,f in zip(tab('E','pairs'),[19101,19072],[9550,9536],[13075319,13054784],[48355,48283]):
  assert int(m['features'])==n and int(m['anchors'])==k and int(m['held'])==n-k
  assert m['candidates']=='1370' and m['supported']=='True' and m['moved']=='2'
  assert m['unique']==m['hash_assigned']=='1369' and int(m['assigned_tests'])==1369*(n-k)==v
  assert m['no_candidate']==m['bg_direct_fail']=='1' and m['bg_assigned']=='1367' and m['bg_moved']=='0'
  assert m['multiple']==m['competing']==m['held_fail']=='0'
  assert m['direct_conflict_lines']=='3' and int(m['direct_fail'])==f
 assert [z['mode']for z in tab('E','pairs')]==['exact','id_only']
 hit=tab('E_check','target_counts')
 assert [z['line']for z in hit]==['ACH-001096','ACH-001196']
 assert all(int(z['direct'])==int(z['direct_anchor'])+int(z['direct_held'])==16137 and z['cross_held']==z['cross_anchors']=='0' and z['direct_held']=='8083'for z in hit)
 assert c['nominal_errors']-sum(int(z['direct'])for z in hit)==16081 and 19101*1370==26168370
 assert all(z['changed_anchor_control_held_fail']=='8083' and z['one_coord']=='1050'for z in tab('E') if z['mode']=='exact')
 rules={a['rule']:a for a in tab('E_check','rules')}
 for e0,n in zip([1,2,4,8,16,32,64,256,9550],[16,565,1353]+[1369]*6):
  z=rules['within_'+str(e0)]
  assert int(z['unique'])==n and int(z['tested'])==n*(19101-e0) and z['failed_entries']=='0'
  assert n+sum(int(z[k])for k in ('ambiguous','competing','no_match'))==1370
 for k in ('within_9550','anchor_hash','opposite_half','full_hash'):
  z=rules[k];assert z['unique']=='1369' and z['reciprocal_pairs']=='1' and z['passed_same']=='1367' and z['other_moves']=='0' and z['targets']=='True'
 assert rules['within_9550']['held_max']=='0.0' and rules['full_hash']['tested']=='0'
 assert rules['negative_anchor']['failed_lines']=='2' and rules['negative_full_hash']['unique']=='1367'
 assert int(rules['negative_anchor']['failed_entries'])==2*8083
 rank=tab('E_check','rank');assert len(rank)==4 and all(z['crossed_rank']==z['top_ties']=='1' and z['nonfinite']=='0'for z in rank)
 assert [(z['nominal_rank'],round(float(z['nominal']),3))for z in rank if z['part']=='held']==[('8',.914),('5',.914)]
 fig=json.loads((r/'cross/figure/figure_record.json').read_text())
 assert fig['script']==sha((r/'cross/figure/fig_s4_v2.py').read_bytes())
 assert all(sha((r/'cross/observed'/t).read_bytes())==h for t,h in fig['inputs'].items())
 assert sha((r/'cross/figure/source.tsv').read_bytes())==fig['outputs']['source.tsv']
 assert sha((r/'cross/figure/Supplementary_Fig_4.pdf').read_bytes())==fig['outputs']['Supplementary_Fig_4.pdf']
 with zipfile.ZipFile(r/'reviewer02.zip') as h:
  assert sha(h.read('stratified/inputs/L1000_Controls.tsv'))=='3c0e30df75abe639c1dcb4efcc83ba0781df5ce2f6e671a497f6f9a13b52312a'
 print('DepMap 21Q2 and 21Q3, two locked analyses, Table 7 and supplementary figure inputs verified.')
verify_depmap()

print('Aggregate invariants passed. These are consistency checks only.')
if '--full' in sys.argv:
 with tempfile.TemporaryDirectory() as w:
  with zipfile.ZipFile(r/'reviewer02.zip')as f:
   assert sha((r/'reviewer02.zip').read_bytes())=='6ff6ce0eab2eb9bfdb737a0f32460eafdaa7ea3020787a91f6490c588aa7b555'
   assert all((Path(w)/k).resolve().is_relative_to(Path(w).resolve()) for k in f.namelist())
   f.extractall(w)
  # Both original scripts remain byte-identical. Use a separate derived verifier and summation file.
  # The original verifier reads and checks the original manifest, even on the portable run.
  from fractions import Fraction
  def oldtab(n):return list(csv.DictReader((Path(w)/'stratified'/n).open(encoding='utf-8'),delimiter='\t'))
  H={l['stratum']:int(l['batches']) for l in oldtab('checked_estimates/strata.tsv')}
  U=oldtab('live/files.tsv')
  for l in oldtab('checked_estimates/weights.tsv'):
   def W(i):return Fraction(H[i['stratum']]*(1 if l['estimator']=='batch' else int(i['batch_size'])),12)
   for label,rows in [('sum_weights',U),('success_weight',[i for i in U if i['status']=='integer_only'])]:
    s=sum(W(i)for i in rows)
    assert float(s)==float(l[label])
    print('rational check',l['estimator'],label,s)
  a=Path(w)/'verify.py';f=Path(w)/'stratified/summarise_release.py'
  assert sha(a.read_bytes())=='2249934cc193f4f1c10407490b9406746bd72797e71e5b39eee4ad7ee2356f8e'
  assert sha(f.read_bytes())=='36964d0f708ac5966dfe4a9d89ed1e55a842d929d4cddb1c7f6bcb110f64013d'
  st=f.read_text(encoding='utf-8');assert st.count('=sum(w(r) for r in A')==3
  (f.parent/'sum_portable.py').write_text(st.replace('=sum(w(r) for r in A','=math.fsum(w(r) for r in A'),encoding='utf-8')
  alt=a.read_text(encoding='utf-8');assert alt.count('summarise_release.py')==1
  (a.parent/'verify_portable.py').write_text(alt.replace('summarise_release.py','sum_portable.py'),encoding='utf-8')
  subprocess.run([sys.executable,'-I','-B',str(Path(w)/'verify_portable.py'),'--with-numpy'],check=True,cwd=w)
  for n in ('paired_check.py','identify.py','match_rows.py'):assert (r/'cross/companion'/n).read_bytes()==(Path(w)/'companion'/n).read_bytes()
  q=Path(w)/'simulation'
  subprocess.run([sys.executable,'-I','-B',str(r/'cross/geo.py'),str(q),'test'],check=True)
  assert not json.loads((q/'test/run.json').read_text())['errors']
 subprocess.run([sys.executable,'-I','-B',str(r/'demo.py')],check=True)
 print('Previous review pack and offline simulation passed.')

if '--depmap-test' in sys.argv:
 with tempfile.TemporaryDirectory() as w:
  for f in ('dep21.py','external_check.py'):
   subprocess.run([sys.executable,'-I','-B',str(r/'cross'/f),w,'test'],check=True,cwd=w,stdout=subprocess.DEVNULL)
  assert all(not json.loads((Path(w)/k/'run.json').read_text())['errors']for k in ['E_test','E_check_test'])
 print('Both DepMap synthetic controls passed without network use.')

if '--full' in sys.argv:
 subprocess.run([sys.executable,'-I','-B',str(r/'test_compare.py')],cwd=r,check=True)
 for dataset,ids,rc in [('swap.tsv','anchors.txt',1),('ref.tsv','anchors.txt',1),('ref.tsv','alternate.txt',0)]:
  ex=r/'example'
  a=subprocess.run([sys.executable,'-I','-B',str(r/'compare_release.py'),'--reference',str(ex/'ref.tsv'),'--export',str(ex/dataset),'--anchors',str(ex/ids),'--atol','0.00001'],capture_output=True,encoding='utf-8')
  assert a.returncode==rc
  q=json.loads(a.stdout)
  if dataset=='swap.tsv':assert q['by_id']['above']==2 and q['exact_full']['assigned']==3 and q['exact_full']['different_id']==2 and q['by_subset']['tested']==1 and q['by_subset']['above']==0 and q['by_subset']['counts']['unique']==1
 print('All three published usage examples passed.')
