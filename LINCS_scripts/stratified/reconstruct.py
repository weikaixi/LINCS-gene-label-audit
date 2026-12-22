"""Reconstruct the committed sample from the archived control catalogue and prior batch sets."""
import csv,io,hashlib,collections,zipfile,sys,json
from pathlib import Path
assert __debug__
def sha(x):return hashlib.sha256(x).hexdigest()
here=Path(__file__).resolve().parent
f=here/'inputs'
def tab(fp,sep='\t'):
 return list(csv.DictReader(io.StringIO(fp.read_bytes().decode('utf-8-sig')),delimiter=sep))
cat=f/'L1000_Controls.tsv'
assert sha(cat.read_bytes())=='3c0e30df75abe639c1dcb4efcc83ba0781df5ce2f6e671a497f6f9a13b52312a'
rows=tab(cat)
assert len(rows)==len(set(r['persistent_id'] for r in rows))==12238
with zipfile.ZipFile(here.parent/'initial/SourceTables.zip') as z:
 ri=list(csv.DictReader(io.StringIO(z.read('reproduction/outputs/S34_inventory.csv').decode('utf-8-sig'))))
 E={r['local_layout'].split('/')[-1] for r in ri if r['local_layout'].endswith('UnTrt.tsv.gz')}
 assert len(E)==117
T0=tab(f/'prior_attempts.tsv')
assert len(T0)==26
historic={t['batch'] for t in T0}
G=collections.defaultdict(list)
for r in rows:G[r['batch']].append(r['persistent_id'])
assert len(G)==1101
seen={r['batch'] for r in rows if r['persistent_id'].split('/')[-1] in E}
assert len(seen)==27
assert len(historic)==26
excluded=seen|historic
assert excluded<=G.keys()
K={x.split('_')[1] for x in seen}
def group(b):
 prefix,cell,time0=b.split('_')
 return ('XPR' if prefix.startswith('XPR') else 'other')+'__'+('MCF7' if cell in {'MCF7','MCF7.311'} else 'prior_label' if cell in K else 'new_label')
groups=[a+'__'+b for a in ('XPR','other') for b in ('MCF7','prior_label','new_label')]
seed='KO-FRAME-20261219-FINAL-v1'
def stable(*s):return sha('|'.join((seed,)+s).encode())
S=[];T=[]
for level in groups:
 candidates=[b for b in G if b not in excluded and group(b)==level]
 n=len(candidates);m=min(12,n)
 S.append(dict(stratum=level,n_batches=n,n_addresses=sum(len(G[b]) for b in candidates),distinct_labels=len({b.split('_')[1] for b in candidates}),chosen=m))
 for rank,b in enumerate(sorted(candidates,key=lambda b:stable('batch',level,b))[:m],1):
  u=min(G[b],key=lambda u:stable('url',level,b,u))
  T.append(dict(stratum=level,rank=rank,batch=b,raw_label=b.split('_')[1],address=u,batch_size=len(G[b]),batch_probability=m/n,address_probability=m/n/len(G[b]),address_weight=n*len(G[b])/m,outcome='NOT_ASSESSED'))
assert len(T)==len({r['batch'] for r in T})==60 and not any(r['batch'] in excluded or r['address'].split('/')[-1] in E for r in T)
assert sum(x['n_batches'] for x in S)==len(G)-len(excluded)
assert len(excluded)==41
for name,x in [('sampling_frame.tsv',S),('candidate_urls.tsv',T)]:
 w=(f/name).read_bytes()
 if name.startswith('candidate'):
  assert sha(w)=='22bd08cf8284899e64c95ab772bc462944749009c2816c0d904557e97a2c13c3'
 assert [{k:str(v) for k,v in item.items()} for item in x]==tab(f/name),name
 print(name,len(x),sha(w))
print('Reconstructed 60 choices. Earlier batch union:',len(excluded))
