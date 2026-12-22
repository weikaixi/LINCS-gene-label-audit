"""Plot the external positive control from immutable aggregate tables. No network access."""
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
import numpy as np
import csv, json, hashlib, sys, platform
from datetime import datetime, timezone
from PIL import Image
base=Path(sys.argv[1]);out=Path(sys.argv[2]);out.mkdir()
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
files={}
def data(k):
 f=base/k;files[k]=sha(f)
 return list(csv.DictReader(f.open(encoding='utf-8'),delimiter='\t'))
r={z['rule']:z for z in data('E_check/rules.tsv')}
t=data('E_check/target_counts.tsv')
a=data('E/pairs.tsv')[0]
assert a['mode']=='exact' and a['supported']=='True' and a['candidates']=='1370'
cut=int(a['anchors']);held=int(a['held'])
ns=[1,2,4,8,16,32,64,256,cut]
ny=[int(r['within_'+str(k)]['unique'])for k in ns]
assert ny==[16,565,1353]+[1369]*6 and r['full_hash']['unique']==a['unique']
assert r['negative_anchor']['failed_entries']=='16166' and r['negative_anchor']['failed_lines']=='2'
assert len(t)==2 and all(int(v['direct_held'])==8083 and v['cross_held']=='0'for v in t)
assert [v['line']for v in t]==['ACH-001096','ACH-001196']
den=2*held
cmp=[sum(int(v['direct_held'])for v in t),sum(int(v['cross_held'])for v in t),int(r['negative_anchor']['failed_entries'])]
assert cmp==[16166,0,16166]
plt.rcParams.update({'font.family':'sans-serif','font.sans-serif':['Arial','DejaVu Sans'],'font.size':7,'svg.fonttype':'none','pdf.fonttype':42,'ps.fonttype':42,'axes.spines.right':False,'axes.spines.top':False,'axes.linewidth':.6,'xtick.major.width':.6,'ytick.major.width':.6,'xtick.major.size':2.5,'ytick.major.size':2.5,'text.color':'#1C3646','axes.labelcolor':'#1C3646','xtick.color':'#1C3646','ytick.color':'#1C3646','axes.edgecolor':'#455E6B','svg.hashsalt':'depmap21'})
navy='#22465B';teal='#087B78';tan='#B76C30';gray='#EAF0F2';pale='#F8E9D9'
fig=plt.figure(figsize=(7.08661417323,3.66141732283))
def title(x,y,lab,desc):
 fig.text(x,y,lab,fontsize=9,fontweight='bold',va='center')
 fig.text(x+.031,y,desc,fontweight='bold',fontsize=8,va='center')
title(.011,.954,'a','Unique matches among 1,370 cell lines')
ax=fig.add_axes([.090,.211,.380,.637])
yr=np.arange(len(ns))
ax.barh(yr,ny,color=[navy]*8+[teal],height=.54,edgecolor='none')
ax.set_yticks(yr,[f'{n:,}'for n in ns]);ax.set_ylim(8.7,-.7);ax.set_xlim(0,1640)
ax.set_xticks([0,500,1000,1370],['0','500','1,000','1,370'])
ax.set_ylabel('Features used to match rows',labelpad=4)
ax.set_xlabel('Mutually unique rows',labelpad=4)
for i,n in enumerate(ny):ax.text(n+30,i,f'{n:,}',va='center',fontsize=7)
fig.text(.087,.043,'One fixed feature order. Teal marks the planned split.',fontsize=6.7)
title(.52,.954,'b','Disagreements per 9,551 held features')
bx=fig.add_axes([.725,.565,.245,.201]);bx.set_xlim(0,2);bx.set_ylim(2,0)
names=['JR','SMSCTR']
for i,row in enumerate(t):
 for j in range(2):
  n=int(row['direct_held'] if j==i else row['cross_held'])
  bx.add_patch(Rectangle((j,i),1,1,fc=pale if n else teal,ec='white',lw=1))
  bx.text(j+.5,i+.5,f'{n:,}',va='center',ha='center',fontweight='bold',fontsize=8,color=navy if n else 'white')
bx.set_xticks([.5,1.5],names);bx.set_yticks([.5,1.5],names)
bx.xaxis.tick_top();bx.xaxis.set_label_position('top');bx.set_xlabel('21Q2 reference',labelpad=4)
bx.set_ylabel('21Q3 query',labelpad=7);bx.tick_params(length=0,pad=3)
for spine in bx.spines.values():spine.set_visible(False)
title(.52,.467,'c','Two lines, 19,102 held comparisons')
cx=fig.add_axes([.725,.156,.245,.231])
cx.barh([0,1,2],cmp,height=.49,color=[navy,teal,tan])
cx.set_xlim(0,den);cx.set_ylim(2.6,-.6)
cx.set_yticks([0,1,2],['Same ID','Matched ID','Partial swap*'])
cx.set_xticks([0,10000,den],['0','10,000','19,102'])
cx.set_xlabel('Disagreements',labelpad=2)
for i,z in enumerate(cmp):
 cx.text(z-610 if z else 440,i,f'{z:,}',ha='right' if z else 'left',va='center',color='white' if z else teal,fontweight='bold')
fig.text(.543,.022,'*Constructed exchange confined to the matching features.',fontsize=6.7)
fig.canvas.draw()
fig.savefig(out/'Supplementary_Fig_4.pdf',dpi=600)
fig.savefig(out/'Supplementary_Fig_4.svg',dpi=600)
fig.savefig(out/'Supplementary_Fig_4.png',dpi=400)
fig.savefig(out/'Supplementary_Fig_4.tiff',dpi=600,pil_kwargs={'compression':'tiff_lzw'})
with Image.open(out/'Supplementary_Fig_4.png') as im:
 im.thumbnail((1170,610),Image.Resampling.LANCZOS)
 im.save(out/'preview.png')
plt.close(fig)
with Image.open(out/'Supplementary_Fig_4.tiff')as im:
 assert all(abs(q-600)<.1 for q in im.info['dpi']) and im.width>4200
assert '<text' in (out/'Supplementary_Fig_4.svg').read_text(encoding='utf-8')
with (out/'source.tsv').open('x',encoding='utf-8',newline='')as f:
 w=csv.writer(f,delimiter='\t');w.writerow(['panel','condition','count','denominator','measure'])
 for k,n in zip(ns,ny):w.writerow(['a',k,n,1370,'unique matches'])
 for i,row in enumerate(t):
  for j in range(2):w.writerow(['b','21Q3 '+names[i]+' vs 21Q2 '+names[j],row['direct_held'] if i==j else row['cross_held'],held,'disagreements'])
 for name,z in zip(['same ID','matched ID','synthetic anchor exchange'],cmp):w.writerow(['c',name,z,den,'disagreements'])
meta=dict(schema='EXT.3C.figure2',utc=datetime.now(timezone.utc).isoformat(),script=sha(Path(__file__)),python=platform.python_version(),mpl=matplotlib.__version__,numpy=np.__version__,inputs=files,outputs={j.name:sha(j)for j in out.iterdir()})
with (out/'figure_record.json').open('x')as f:json.dump(meta,f,indent=2)
print(meta['inputs'],meta['outputs']['Supplementary_Fig_4.png'])
