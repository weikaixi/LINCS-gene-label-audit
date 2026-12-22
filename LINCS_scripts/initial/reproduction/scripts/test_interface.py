"""Synthetic interface checks for the two diagnostics. No observations from LINCS."""
from pathlib import Path
import tempfile, json,subprocess,sys
import numpy as np
p=Path(__file__).resolve().parent
sys.path.insert(0,str(p))
from match_rows import read,run
ex=p.parent/'synthetic'
def command(name,args,rc):
    a=subprocess.run([sys.executable,'-B',str(p/(name+'.py')),*args],text=True,capture_output=True,check=False)
    if a.returncode!=rc:raise AssertionError(a.stderr)
    return json.loads(a.stdout)
for g,code,status in [('as_labelled.tsv',0,'DISPLAYED_ONLY'),('integer.tsv',1,'NUMERIC_ONLY')]:
    v=command('audit',['--reference',str(ex/'reference.tsv'),'--export',str(ex/g)],code)
    assert v['decision']==status
for g,code,status,idx in [('anchor_ids.txt',1,'COMPLETE_PERMUTATION',[3,0,2,1]),
                            ('one_anchor.txt',1,'PARTIAL_TRANSFER',[3,-1,2,-1])]:
    v=command('match_rows',['--reference',str(ex/'row_reference.tsv'),'--export',str(ex/'row_export.tsv'),
                              '--atol','0','--anchors',str(ex/g)],code)
    assert v['status']==status and v['export_to_reference']==idx and v['entries_above_tolerance']==0
x=read(ex/'row_reference.tsv')
z=read(ex/'row_export.tsv')
both=['P1','P2']
assert run(x,x,both,0)['status']=='COMPLETE_IDENTITY'
wrong=(z[0],z[1].copy())
wrong[1][:,0]+=1
assert run(x,wrong,both,0)['status']=='TRANSFER_FAILED'
flat=(x[0],np.zeros_like(x[1]))
assert run(flat,flat,both,0)['status']=='UNRESOLVED'
reject=0
for y,ids,tol in [(x,[],0),(x,both,-1),(x,['P1','P1'],0),(x,['missing'],0),
    (x,x[0],0),((['P5']+x[0][1:],x[1]),both,0),(x,both,float('nan'))]:
    try: run(x,y,ids,tol)
    except ValueError:reject+=1
    else:raise AssertionError('Expected invalid inputs to fail')
with tempfile.TemporaryDirectory() as t:
    for kind,b in enumerate(['feature_id\ta\ta\nA\t1\t2\n','feature_id\ta\tb\nA\t1\t2\nA\t3\t4\n',
        'feature_id\ta\tb\nA\t0\tNaN\n','feature_id\ta\tb\nA\t0\n','name\ta\tb\nA\t0\t1\n']):
        tmp=Path(t)/f'synthetic_{kind}.tsv'
        tmp.write_text(b,encoding='utf-8')
        try:read(tmp)
        except ValueError:reject+=1
        else:raise AssertionError('Expected malformed table to fail')
assert reject==12
print('Synthetic checks passed for 4 command-line runs, 3 other decisions and 12 invalid inputs.')
