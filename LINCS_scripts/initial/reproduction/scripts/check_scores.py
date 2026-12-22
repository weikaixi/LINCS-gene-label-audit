"""Independent arithmetic and correspondence checks for the archived score records."""
from pathlib import Path
import math,sys,hashlib,csv,json,itertools
from collections import Counter
from decimal import Decimal
HERE=Path(__file__).resolve().parent
def sha(f):return hashlib.sha256(f.read_bytes()).hexdigest()
def need(x,message):
    if not x:raise ValueError(message)
def verify(folder):
    def csvfile(name):
        with (folder/(name+'.csv')).open(encoding='utf-8-sig',newline='')as f:return list(csv.DictReader(f))
    res=json.loads((folder/'score_checks.json').read_bytes());w=json.loads((folder/'well_checks.json').read_bytes())
    for name,d in res['files'].items():need(sha(folder/name)==d,name)
    need(sha(folder/'well_subsets.csv')==w['sha256'],'Well subset file')
    need(sha(HERE/'well_subsets.py')==w['script'] and sha(HERE/'archived_scores.py')==res['script'],'Script version')
    need(res['notebook']==w['notebook']=='49dec18acc22a3680b09c6574a93dad99335ef7c1775036cf3d6fedf9dba731b','Notebook digest')
    h=csvfile('headings');v=csvfile('visible_scores');ls=csvfile('well_subsets');roster=csvfile('profile_membership')
    need(len(h)==6 and sum(int(q['implemented']) for q in h)==3 and all(q['cell']=='44' and q['visible_html']==q['plain_text']==q['agreeing']=='10' and q['conflicts']=='0'for q in h),'Archived display')
    methods={'RANKSUM','TTEST','FC'}
    need(len(v)==60 and len({(i['precision'],i['method'],i['symbol'])for i in v})==60 and len(set(i['symbol']for i in v))==10,'Scored cells')
    need(all(i['method']in methods and i['printed']==i['plain_text']for i in v),'Two formats')
    for r in v:
        t=.5*10**Decimal(r['printed']).as_tuple().exponent+1e-12
        need(float(r['tolerance'])==t,'Tolerance')
        for k in ('displayed','aligned'):
            e=abs(float(r['printed'])-float(r[k+'_score']))
            need(e==float(r[k+'_error'])and (e<=t)==(k=='displayed'),'Difference')
        need(r['interpretation']=='displayed_only','Choice')
    def sets(role):
        z={q['profile'].split(':')[-1] for q in roster if q['role']==role}
        return {','.join(r) for i in range(1,len(z)+1)for r in itertools.combinations(sorted(z),i)}
    N=[sets('target'),sets('control')];expect=set(itertools.product(*N))
    need(len(roster)==len({r['profile']for r in roster})==32 and len(expect)==1533,'Wells')
    need(len(ls)==6132 and all(r['undefined']=='0' for r in ls),'No scores omitted')
    for p in ('native','canonical'):
        z0=[r for r in v if r['precision']==p]
        need(len(z0)==30 and [sum(float(r['printed'])*float(r['aligned_score'])<0 for r in z0 if r['method']==m) for m in ['FC','TTEST','RANKSUM']]==[5,5,4],'Sign changes')
        for k in ('displayed','aligned'):
            rows=[r for r in ls if r['precision']==p and r['order']==k]
            need(len(rows)==1533 and {(r['target_wells'],r['control_wells'])for r in rows}==expect,'Subset coverage')
            need(all(int(r['total'])==sum(int(r[y])for y in ['ratio','welch','rank_sum']) for r in rows),'Score tallies')
            seen=Counter(int(z['total']) for z in rows)
            need(seen==({30:1,1:1,0:1531} if k=='displayed' else {0:1533}),'Subset counts')
            need(all(z['n_target']=='6' and z['n_control']=='26' for z in rows if z['total']=='30'),'Complete match roster')
    print('Archived scores checked. 30 paired comparisons in two formats, 10 symbols, 3 methods, 2 precision regimes, 1,533 combinations per regime and order.')
if __name__=='__main__':verify(Path(sys.argv[1])if len(sys.argv)>1 else HERE.parent.parent/'supplement'/'Archived_scores')
