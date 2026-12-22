"""Verify the additional block and intact well sensitivity from distributed tables."""
from pathlib import Path
import math,csv,hashlib,sys,json
from collections import Counter,defaultdict
HERE=Path(__file__).resolve().parent
BASE=HERE.parent
def sha(f):return hashlib.sha256(f.read_bytes()).hexdigest()
def need(x,message):
    if not x:raise ValueError(message)
def verify(folder):
    def load(f):
        with f.open(encoding='utf-8-sig',newline='')as fp:return list(csv.DictReader(fp))
    def table(n):return load(folder/(n+'.csv'))
    res=json.loads((folder/'extra_checks.json').read_bytes())
    for name,q in res['files'].items():need(sha(folder/name)==q,name)
    need(res['script']==sha(HERE/'block_extension.py'),'Calculation script')
    p=json.loads((BASE/'inputs/control_sources.json').read_bytes())
    h=json.loads((BASE/'inputs/additional_blocks.json').read_bytes())
    z=table('block_inventory')
    need(len(z)==len(h)==12 and sum(int(i['end_inclusive'])-int(i['start_inclusive'])+1 for i in z)==9237837,'Extra intervals')
    need(h==[[int(v[k])for k in ('profile_start','gene_start','start_inclusive','end_inclusive')]+[v['sha256']] for v in z],'Additional block ledger')
    need(set(v['path'] for v in z).isdisjoint({'ranges/target/%012d_%012d.bin'%(lo,hi) for _,_,lo,hi,d in p['target_ranges']+p['block_ranges']}),'Intervals in first table')
    ranges={tuple(r)for r in p['target_ranges']+p['block_ranges']+h}
    coverage=defaultdict(set)
    for i,j,lo,hi,d in ranges:coverage[i].add(j)
    need(len(ranges)==res['ranges'] and len(coverage)==45,'Range counts')
    expected={u for u,k in p['block_index'].items() if len(coverage[k-k%262])==13}
    rows=table('profile_scope')
    need(len(rows)==len(set(r['profile'] for r in rows))==88,'Profile set')
    need({r['profile']for r in rows if r['panel']=='panel'}==set(p['block_index']),'Complete roster')
    need(len(expected)==5 and expected=={r['profile'] for r in rows if r['panel']=='panel' and r['checked_features']=='12328'},'Coverage selection')
    full=[r for r in rows if r['checked_features']=='12328']
    need(all(float(r['max_full_error'])<=1e-6 for r in full) and len(full)==11,'Numerical tolerance')
    need(Counter(r['target'] for r in full)==dict(JAK1=4,BATF2=1,NR1I2=6),'Coverage by target')
    feat=table('feature_scope')
    need(len(feat)==30 and len(set((r['target'],r['wells'],r['feature_set'])for r in feat))==30,'Scope')
    features={'all':12328,'first':1000,'remainder':11328,'landmark_first':197,'landmark_remainder':781,'landmark_all':978}
    vals={}
    for r in feat:
        n=int(r['features']);k=int(r['k']);m=int(r['overlap'])
        need(n==features[r['feature_set']] and k==(20 if n<=978 else 100) and 0<=m<=k,'Size')
        need(math.isclose(float(r['independent_expectation']),k*k/n) and abs(float(r['spearman']))<=1,'Descriptive reference or correlation')
        need(0<=int(r['sign_disagreement'])<=n and 0<int(r['included'])<=int(r['original']),'Bounds')
        vals.setdefault(r['wells'],{})[r['feature_set']]=m
    need([vals[k]['all']for k in ['H06','N14','E22','H06,N14','F08,F24']]==[2,2,1,2,3],'All-gene overlap')
    need(all(set(v)==set(features)and v['landmark_all']==0 for v in vals.values()),'Landmarks')
    scores=table('well_scores')
    need(len(scores)==4 and len(set((r['method'],r['precision'])for r in scores))==4,'Equal-well sensitivity')
    for r in scores:
        need([int(r[z])for z in ('symbols','target_wells','control_wells','undefined','largest_cutoff_tie')]==[12327,2,9,0,1],'Well score inputs')
        need(int(r['overlap'])==dict(ratio=49,welch=9)[r['method']]==sum(int(r[z])for z in ('upper','lower','switched')),'Well overlaps')
    print('Four sensitivity tables checked. Five of 82 knockout profiles have all 13 blocks. The two-well comparisons retain 49 and 9 of 200 symbols.')
if __name__=='__main__':verify(Path(sys.argv[1])if len(sys.argv)>1 else BASE.parent/'supplement'/'Block_sensitivity')
