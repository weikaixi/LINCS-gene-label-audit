"""Independent arithmetic, using only the CSV representations."""
import csv,sys,statistics,math,itertools,json,hashlib
from collections import Counter
from pathlib import Path
src=Path(sys.argv[1])
def num(i):
    f,=src.glob(f'S{i:02d}_*.csv')
    with f.open(encoding='utf-8-sig',newline='') as fp:return list(csv.DictReader(fp))
def ok(v,tag):
    if not v:raise ValueError(tag)
def total(q,k):return sum(int(z[k]) for z in q)
def med(q,k):return statistics.median(float(z[k]) for z in q)
F=num(2);U=num(3)
ok(len(F)==163 and len({u['public_url'] for u in U})==163,'File URLs')
ok(len({x['file_key'] for x in F})==len(F) and {x['file_key'] for x in U}=={x['file_key'] for x in F},'File keys')
ok(sum(z['sha256']=='NA' for z in F)==7 and all(len(z['sha256'])==64 or z['original_request']=='HTTP 403' for z in F),'File digests')
d=num(4);a=[x for x in d if x['state']=='integer'];hist=num(6);profile=lambda x:{v['profile'] for v in x}
ok(len(d)==len(profile(d))==334 and len(a)==302,'Columns')
ok(len(profile(a)&profile(hist))==23 and len(profile(d)&profile(hist))==24 and len(profile(a)|profile(hist))==333,'Panel nesting')
ok(len(profile(d)|profile(hist))==364,'Scope')
ok(sum(i['status']=='HTTP 403' for i in num(5))==7,'Unresolved requests')
ok(len({z['file_key'] for z in a})==115,'Numeric exports')
ok(total(a,'finite')==302*12328 and total(a,'n_displayed')==3722976 and total(a,'n_integer')==0,'Values')
ok(all(float(x['max_integer'])==2**-49 and float(x['max_displayed'])>10 for x in a),'Magnitude')
ok(sum(x['state']=='absent_source_id' and int(x['finite'])==0 for x in d)==6,'No source ID')
ok(sum(x['state']=='missing_local_vector' for x in d)==26,'No vector')
w=num(8)
ok(len(w)==80==total(a,'finite')-total(a,'n_displayed') and total(w,'exact')==75 and all(z['displayed_id']!=z['matched_id'] for z in w),'Within-tolerance entries')
ok(total(num(9),'n_displayed_landmark')==302*978-5,'Landmarks')
ok(len(num(10))==302 and all(min(float(z['max_displayed']),float(z['max_integer']))>1e-5 for z in num(10)),'Mispair test')
ok(len(num(11))==6 and total(num(11),'n_displayed')==0,'Complete comparators')
ok(len(num(12))==82 and total(num(12),'genes')==82000 and total(num(12),'above_limit')==0 and total(num(12),'eligible')==75,'Matched panel')
ok(total(num(13),'matching_files')==27 and len(num(13))==40 and len(num(14))==27,'Target selection')
cc=[x for x in num(15) if x['subset']=='all' and x['genes']=='block']
ok(len(cc)==27 and all(float(z['rho_displayed'])<0<float(z['rho_source']) for z in cc),'Cross-file correspondence')
q=[x for x in num(16) if x['subset']=='all' and x['genes']=='block' and int(x['k'])==100]
ok(med(q,'overlap')==9 and med(q,'sign_changes')==493 and all(int(x['displayed_tie'])==int(x['source_tie'])==1 for x in q),'Contrasts')
ok(len(set(z['batch'] for z in q))==11,'Batches')
for z in num(17):
    q1=[y for y in num(16) if all(y[k]==z[k] for k in ('batch','genes','subset','k'))]
    ok(med(q1,'overlap')==float(z['overlap']),'Group medians')
st=num(18)
ok([total(st,k) for k in ['match_export','match_displayed','match_integer']]==[100,0,100] and len(profile(st))==20 and len(set(z['symbol'] for z in st))==5,'Display')
for z in st:
    for k in ('export','displayed','integer'):ok((float(z['error_'+k])<=float(z['tolerance']))==bool(int(z['match_'+k])),'Rounding')
n=num(22);q2=num(20)
for v in [k for k in q2 if int(k['k'])==100]:
    g=[x for x in n if (x['method'],x['precision'])==(v['method'],v['precision'])]
    c=Counter((int(x['displayed']),int(x['source'])) for x in g)
    ok(all(sum(abs(int(z[key])) for z in g)==200 for key in ('displayed','source')),'Membership')
    ok(c[1,1]==int(v['upper']) and c[-1,-1]==int(v['lower']) and c[1,-1]+c[-1,1]==int(v['opposite']),'Signed tails')
    ok(400-len(g)==int(v['pooled']),'Unsigned overlap')
a1=num(23);a2=num(24)
for z in a1:
    pool=[r for r in a2 if r['method']==z['method'] and r['design']==z['design']]
    ok(len(pool)==int(z['runs']) and med(pool,'pooled')==float(z['median']),'Calibration')
ok([int(float(z['median'])) for z in a1 if z['design']=='split']==[88,66],'Well splits')
ok([int(float(z['median'])) for z in a1 if z['design']=='permuted']==[46,10],'Permutations')
wells=Counter(x['well'] for x in num(32))
ok(len(wells)==9 and sum(wells.values())==26,'Files')
parts={tuple(sorted(q['four_wells'].split(','))) for q in num(25)}
ok(parts==set(itertools.combinations(sorted(wells),4)) and len(parts)==126,'Exhaustive split')
ok(len(num(27))==978 and all(sum(int(q[k]) for k in ('displayed_only','numeric_only','both','neither'))==int(q['columns']) for q in num(26)),'Sentinels')
for view in ('source','numeric'):ok(total([z for z in num(28) if z['reference']==view],'count')==12328,'Heatmaps')
ok(len(num(29))==20 and all(z['observed']==z['expected'] for z in num(29)),'Tests')
ok(len(num(30))==637 and len(num(34))==787,'Source coverage')
ok(sum(int(z['selected']) for z in num(31))==14,'Cell panel')
ok(int(num(35)[-1]['compared'])==333,'Union')
print('PASS. Independent CSV arithmetic verified identity, coverage, errors, ranks, partitions and the input inventory.')
print('302 current profiles. A total of 333 including unique historical comparisons. The 23 duplicates are counted once.')
print('3,722,976 above threshold and 80 within it. Of 80, 75 have exactly equal values.')
print('27 target files across 11 batches. All 126 intact partitions reproduced. All printed-value matches recalculated.')
