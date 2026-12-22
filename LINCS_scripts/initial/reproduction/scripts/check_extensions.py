"""Independent arithmetic for the 17 late sensitivity CSV files. No third-party imports.
Use --supplement and --tables only when results are stored outside the package.
"""
from pathlib import Path
import argparse, csv, hashlib, json, statistics, math, sys
from collections import Counter, defaultdict
from statistics import median
P=Path(__file__).resolve().parent
BASE=P.parent
def need(expr,msg):
    if not expr:raise ValueError(msg)
def read(path):
    with path.open(encoding='utf-8-sig',newline='')as f:return list(csv.DictReader(f))
def sha(f):return hashlib.sha256(f.read_bytes()).hexdigest()
def lq(x,alpha):
    y=sorted(x);i=(len(y)-1)*alpha
    j=math.floor(i)
    return y[j]+(i-j)*(y[math.ceil(i)]-y[j])
def check_draws(r,arr):
    m=float(r['observed'])
    tallies=[sum(x<m for x in arr),sum(x==m for x in arr),sum(x>m for x in arr)]
    need(tallies==[int(r[k])for k in ['less','equal','greater']],'Draw counts')
    for p,k in zip([.025,.5,.975],['q025','median','q975']):
        need(abs(lq(arr,p)-float(r[k]))<1e-10,'Quantile')
def verify(sub,tables):
    def cov(q,name):
        return read(sub/q/(name+'.csv'))
    def S(n):return read(next(tables.glob(f'S{n:02d}_*.csv')))
    cal='Calibration';pl='Plate_sensitivity';bl='Block_sensitivity';dl='Deletion';tl='Term_sensitivity'
    sel=[(cal,'panel_checks'),(pl,'plate_checks'),(bl,'extra_checks'),(tl,'term_checks'),(dl,'deletion_checks')]
    count=0
    for fold,k in sel:
        v=json.loads((sub/fold/(k+'.json')).read_bytes())
        items=v.get('files') if fold!=dl else {'deletions.csv':v['sha256']}
        need(set(items)=={f.name for f in (sub/fold).glob('*.csv')},'Unexpected CSV set')
        for f,d in items.items():need(sha(sub/fold/f)==d,'Unexpected '+f)
        count+=len(items)
    need(count==17,'Sensitivity file count')
    batches=cov(cal,'control_batches')
    need(len(batches)==len({r['batch']for r in batches})==27,'Batch denominator')
    need([sum(int(r[k])for r in batches)for k in ('files','selected','included','no_vector','no_source_id')]==[117,334,302,26,6],'Batch totals')
    need(sum(int(r['included'])>0 for r in batches)==25 and sum(r['included']==r['selected']for r in batches)==21,'Batch completeness')
    anchors=cov(cal,'anchor_values')
    need(len(anchors)==24 and all(float(r['GAPDH'])==float(r['C3orf14'])==float(r['maximum'])==15 for r in anchors),'Anchor maxima')
    A=cov('Row_matching','anchors');ids={k:[a['profile']for a in A if a['dataset']==k]for k in ('control','NR1I2')}
    need(set(ids['control'])=={r['profile']for r in anchors} and set(ids['control']).isdisjoint(ids['NR1I2']),'Anchor identities')
    ids3=[r for r in cov('Row_matching','identification')if r['anchors']=='3' and r['dataset']in ids]
    need(len(ids3)==len({x['index_sha256']for x in ids3})==2 and all(r['mutual']=='12321' for r in ids3),'Three-anchor disambiguation')
    positions={r['file_key']:r['profile'].split(':')[-1] for r in S(12)}
    expected={(r['batch'],r['target'],positions[r['file_key']],r['genes']):int(r['overlap'])for r in S(16)if r['subset']=='all'and (r['genes'],r['k']) in [('block','100'),('block_landmarks','20')]}
    need(len(expected)==54,'Core file overlaps')
    rf=cov(cal,'panel_files');rd=cov(cal,'panel_draws');rs=cov(cal,'panel_reference')
    need((len(rf),len(rd),len(rs))==(54,2000,4),'References')
    for tag in ('block','block_landmarks'):
        files=[u for u in rf if u['features']==tag];groups=defaultdict(list)
        for j,r in enumerate(files):
            groups[r['batch']].append(j)
            need(expected[(r['batch'],r['target'],r['well'],tag)]==int(r['observed']),'Core file order')
        need((len(files),len(groups))==(27,11),'Related files')
        def batch_median(q):return median([median(q[j]for j in grp)for grp in groups.values()])
        draws=[u for u in rd if u['features']==tag]
        need([int(u['draw'])for u in draws]==list(range(1,1001)),'Draw order')
        runs=[]
        for row in draws:
            v=[int(row[f'well_{i:02d}'])for i in range(1,28)]
            need(median(v)==float(row['file_median']) and batch_median(v)==float(row['batch_median']),'Per-draw summaries')
            runs.append(v)
        for j,r in enumerate(files):check_draws(r,[u[j] for u in runs])
        obs=[int(u['observed']) for u in files]
        for rule,fn in [('file_median',median),('batch_median',batch_median)]:
            r,=[u for u in rs if (u['features'],u['summary'])==(tag,rule)]
            need(float(r['observed'])==fn(obs),'Observed panel summary')
            check_draws(r,[fn(u)for u in runs])
    rows=cov(pl,'rna_records')
    need(len(rows)==len({x['profile']for x in rows})==len({(r['rna_plate'],r['coordinate'])for r in rows})==375,'Profile and plate identity')
    mf=[r for r in rows if r['panel']=='MF'];tb=[r for r in rows if r['panel']=='TB'];tr=[r for r in rows if r['panel']=='TR']
    need((len(mf),len(tb),len(tr))==(287,82,6),'Profile counts')
    plates={r['rna_plate']for r in tb if r['eligible']=='1'}
    fail=Counter((r['qc_pass'],r['plate_in_frame'])for r in mf)
    need(len(plates)==31 and fail=={('1','1'):261,('0','1'):1,('0','0'):12,('1','0'):13},'Control selection')
    need(all((r['eligible']=='1')==(r['qc_pass']=='1' and r['rna_plate']in plates)for r in mf),'Control selection rule')
    need(sum(r['eligible']=='1'for r in tb)==75,'Target eligibility')
    mp={r['rna_plate']for r in tr};mc=[r for r in mf if r['rna_plate']in mp]
    need(len(mp)==3 and len(mc)==26 and len({r['coordinate']for r in tr+mc})==11 and len({r['construct']for r in tr})==2,'Plate arms')
    need(sorted(Counter(r['coordinate']for r in mc).values())==[2]+[3]*8,'Position totals')
    targets=cov(pl,'target_origin');T={r['target']for r in S(12)}
    need(Counter(r['prior_panel']for r in targets)=={'IFN':15,'DUB_MCF7':25} and Counter(r['prior_panel']for r in targets if r['target']in T)=={'IFN':11,'DUB_MCF7':3},'Panel origins')
    v=cov(pl,'paired_scope');z=cov(pl,'paired_effect')
    need(len(v)==len(z)==27 and sum(int(r['used'])for r in v)==sum(r['rna_plate']in plates for r in tb)==76 and all(int(r['used'])>0 for r in v),'Pairing')
    q=[int(r['overlap'])for r in z]
    need([min(q),median(q),max(q)]==[4,9,13],'Same-plate overlaps')
    plate=cov(pl,'plate_scores');invalid={(r['design'],r['method']):int(r['undefined'])for r in plate if r['undefined']!='0'}
    need(len(plate)==22 and invalid=={('only_X1','Welch'):2,('only_X2.L2','Welch'):1,('only_X3.L2','Welch'):5,('omit_X2.L2','Welch'):2},'Missing scores')
    for r in plate:
        if int(r['undefined']):need(r['shared']=='NA','Invalid ranking must remain missing')
        else:need(sum(int(r[k])for k in ['upper','lower','switched'])==int(r['shared']),'Tail balance')
    allrows=cov(dl,'deletions')
    dels=[x for x in allrows if x['role']!='runner_up']
    others=[x for x in allrows if x['role']=='runner_up']
    need(len(others)==4 and all(x['matches']==('published_fc_recipe_ZZZ3' if x['order']=='displayed' else 'none')for x in others),'Intact-file runner-up')
    need(len(dels)==128 and {r['omitted'] for r in dels}=={r['profile'] for r in tr+mc}and len({(r['precision'],r['order'],r['omitted'])for r in dels})==128,'Deletion identities')
    need(all(int(r['n_target'])+int(r['n_control'])==31 and all(int(r[k])==0 for k in ['ratio','welch','rank_sum','total','undefined'])for r in dels),'Single omission')
    scores=cov('Archived_scores','visible_scores')
    rscores=[abs(float(r['printed']))for r in scores if r['method']=='RANKSUM'and r['precision']=='native']
    extreme=6*26/2/math.sqrt(6*26*33/12)
    need(len(rscores)==10 and sum(abs(x-extreme)<=5.00001e-7 for x in rscores)==5,'Rank sum saturation')
    inv={r['local_layout']:r['sha256'] for r in S(34)}
    other={r['path']:r['sha256']for r in cov(bl,'block_inventory')+cov(tl,'term_input')}
    need(len(inv)==787 and len(other)==13 and not set(other)&set(inv),'Input union')
    terms=cov(tl,'term_ranks')
    need(len(terms)==len({tuple(r[k]for k in ('background','method','query','assignment','precision'))for r in terms})==72,'Focal settings')
    counts={}
    for r in terms:
        n,t,k,h=[int(r[k])for k in ['N','term_size','query_size','hits']]
        q=sum(math.comb(t,v)*math.comb(n-t,k-v)for v in range(h,min(k,t)+1))/math.comb(n,k)
        need(abs(q-float(r['tail_score']))<1e-13,'Exact hypergeometric tail')
        need(int(r['terms'])==757 and float(r['rank_float'])==float(r['rank_exact'])==(int(r['first_exact'])+int(r['last_exact']))/2,'Focal midrank')
        if r['precision']=='canonical':counts[(r['background'],r['method'],r['assignment'],r['query'])]=(t,h,float(r['rank_exact']))
    previous=json.loads((sub/tl/'earlier_check.json').read_bytes())['rows']
    need(len(previous)==len(counts)==36 and {tuple(x[:4]):tuple(x[4:])for x in previous}==counts,'Earlier summary versus current ranks')
    print('PASS. Recomputed 54 per-file and four panel reference distributions over 1,000 draws per feature set.')
    print('PASS. Verified 375 annotated plate-position units, 128 deletions and 72 focal upper tails. Preserved four incomplete rankings.')
    print('PASS. The extension adds 13 unique source items to the original 787. This offline check does not re-read source bytes.')
if __name__=='__main__':
    a=argparse.ArgumentParser(description=__doc__)
    a.add_argument('--supplement',type=Path,default=BASE.parent/'supplement')
    a.add_argument('--tables',type=Path,default=BASE/'outputs')
    opt=a.parse_args();verify(opt.supplement,opt.tables)
