"""Rights metadata look-up only. Requests version-specific DOI records, no matrix downloads."""
from urllib.request import urlopen,Request
from pathlib import Path
import json,sys,datetime,hashlib
out=Path(sys.argv[1])/'refs'/'rights.json'
assert not out.exists()
records=[]
for doi in ('10.6084/m9.figshare.14541774.v2','10.6084/m9.figshare.15160110.v3','10.6084/m9.figshare.13237076.v3','10.6084/m9.figshare.13237076.v4','10.5281/zenodo.8433206'):
 u='https://api.datacite.org/dois/'+doi
 row=dict(doi=doi,utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),source=u)
 try:
  with urlopen(Request(u,headers={'Accept':'application/json','User-Agent':'DataIntegrityMethods/1.0'}),timeout=10)as res:
   t=res.read(240001);assert len(t)<240001
  d=json.loads(t)['data']['attributes'];assert d['doi'].lower()==doi
  row.update(sha256=hashlib.sha256(t).hexdigest(),bytes=len(t),titles=d['titles'],rights=d.get('rightsList'),url=d['url'])
 except Exception as e:row['error']=str(e)[:95]
 records.append(row);print(doi,row.get('rights'),row.get('error'))
with out.open('x',encoding='utf-8')as f:json.dump(records,f,indent=2,ensure_ascii=False)
