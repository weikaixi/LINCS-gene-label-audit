from pathlib import Path
import tempfile,sys,subprocess,csv,json
assert __debug__
script=Path(__file__).resolve().parent/'cross/companion/paired_check.py'
key=['A','B','C','D'];x=[[1,4,8],[2,5,10],[3,6,9],[3,6,13]]
cases=[('self',key,x,1,'UNRESOLVED',0,2,0),('permuted_rows',key[::-1],x[::-1],1,'UNRESOLVED',0,2,0),
('displaced_values',key,[x[1],x[0],x[2],x[3]],1,'REVIEW_CONFLICT',6,2,0),
('swap_within_tie',key,[x[0],x[1],x[3],x[2]],1,'REVIEW_CONFLICT',2,2,0),
('held_conflict',key,[x[0],x[1][:2]+[11],x[2],x[3]],1,'REVIEW_CONFLICT',1,2,1),
('duplicate_key',['A','A','C','D'],x,2,'INPUT_REJECTED',None,None,None)]
with tempfile.TemporaryDirectory()as w:
 p=Path(w)
 def write(n,ids,z):
  with (p/n).open('w',encoding='utf-8',newline='')as f:
   a=csv.writer(f,delimiter='\t',lineterminator='\n');a.writerow(['feature_id','p1','p2','p3'])
   for k,v in zip(ids,z):a.writerow([k]+v)
 write('ref.tsv',key,x)
 for name,l,y,rc,expect,decl,assign,hold in cases+[('more_information',key,x,0,'ALIGNED_ON_TESTED_PAIRS',0,4,0)]:
  write('export.tsv',l,y)
  (p/'anchors.txt').write_text('p1\np3\n' if name=='more_information' else 'p1\np2\n')
  cmd=[sys.executable,'-I','-B',str(script),'--reference','ref.tsv','--export','export.tsv','--anchors','anchors.txt','--atol','0.00001']
  ans=subprocess.run(cmd,cwd=p,capture_output=True,encoding='utf-8')
  result=json.loads(ans.stdout);m=result.get('position_check',{})
  assert (ans.returncode,result['decision'],result.get('declared_exceedances'),m.get('counts',{}).get('unique'),m.get('entries_above_tolerance'))==(rc,expect,decl,assign,hold)
  print('SYNTHETIC',name,expect,'declared_failures',decl,'assigned',assign,'held_failures',hold)
print('All seven synthetic command-line demonstrations passed.')
