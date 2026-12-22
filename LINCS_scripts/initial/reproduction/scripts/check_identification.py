from pathlib import Path
import csv,hashlib,sys,json
from collections import Counter
p=Path(__file__).resolve().parents[1]
def sha(f):return hashlib.sha256(f.read_bytes()).hexdigest()
def need(x,message):
    if not x:raise ValueError(message)
def verify(folder):
    for stem in ('batch_checks','identification_checks'):
        sheet=json.loads((folder/(stem+'.json')).read_bytes())
        for k,d in sheet['csv_sha256'].items():need(sha(folder/k)==d,'Inconsistent matching input '+k)
        for k,d in sheet['code'].items():need(sha(Path(__file__).parent/k)==d,'Modified script '+k)
    def read(name):
        with (folder/(name+'.csv')).open(encoding='utf-8-sig',newline='') as h:
            return list(csv.DictReader(h))
    fits=read('anchors');hold=read('transfer');v=read('identification')
    positions=read('positions');ambiguity=read('ambiguous');bt=read('batches')
    need([len(x) for x in [fits,hold,v,positions,bt]]==[111,2575,11,12328,14],'Matching records')
    need([int(r['zero_based_export']) for r in positions]==list(range(12328)),'Index')
    for r in v:
        t,a=r['dataset'],int(r['anchors'])
        z=[x for x in hold if x['dataset']==t and int(x['anchors'])==a]
        p=[x['profile'] for x in fits if x['dataset']==t and int(x['position'])<=a]
        need(len(set(p))==a and set(p).isdisjoint(x['profile'] for x in z),'Non-disjoint fit')
        need(len(set(x['profile'] for x in z))==len(z)==int(r['held_profiles']),'Transfer population')
        need(all(int(x['mapped_rows'])==int(r['mutual']) for x in z),'Changing coverage')
        need(sum(int(r[k]) for k in ('mutual','multiple','competing','missing'))==int(r['rows']),'Classification')
        need(sum(int(x['mapped_rows']) for x in z)==int(r['tested_values']),'Transfer values')
        need(sum(int(x['above_tolerance']) for x in z)==int(r['above_tolerance']),'Transfer count')
        need(sum(x['above_tolerance']=='0' for x in z)==int(r['profiles_passing']),'Passing profiles')
        need(max(float(x['max_abs']) for x in z)==float(r['max_abs']),'Maximum error')
        if (t,a) in [('control',24),('NR1I2',3),('block',12)]:
            indices=[int(q[t+'_source']) for q in positions if q[t+'_source']!='NA']
            need(len(indices)==int(r['rows']) and len(set(k for k in indices if k>=0))==int(r['mutual']),'Partial assignment')
            need(hashlib.sha256(''.join(f'{x}\n' for x in indices).encode()).hexdigest()==r['index_sha256'],'Assignment digest')
            alt=next(x for x in bt if x['dataset']==dict(control='XPR008_MCF7.311_96H',NR1I2='F08',block='block')[t])
            need(all(alt[k]==r[k] for k in ('rows','anchors','held_profiles','mutual','other_index','tested_values','above_tolerance','index_sha256')),'Independent tree check')
            if t=='control':need(all(k<0 or j!=k for j,k in enumerate(indices)),'Control mapping')
            else:need(all(k<0 or j==k for j,k in enumerate(indices)),'Target mapping')
    c=[x for x in bt if x['dataset'].startswith('XPR')]
    need(len(c)==11 and sum(r['unresolved']=='0' for r in c)==8,'Batch completeness')
    need(all(int(r['held_profiles'])+int(r['anchors'])==302 and int(r['tested_values'])==int(r['held_profiles'])*int(r['mutual']) and r['above_tolerance']=='0' for r in c),'Batch coverage')
    need(len(set(r['index_sha256'] for r in bt if int(r['rows'])==12328 and r['unresolved']=='0'))==1,'Complete map concordance')
    need(sorted(int(r['above_tolerance']) for r in ambiguity if r['dataset'].startswith('XPR'))==[0,0,161,161],'Ambiguous pairs')
    print('Six matching tables verified. Three mapping digests cross-checked, all profile holdouts disjoint within each fit, 8 of 11 control anchor batches complete.')
if __name__=='__main__':verify(Path(sys.argv[1]) if len(sys.argv)>1 else p.parent/'supplement'/'Row_matching')
