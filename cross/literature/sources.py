import sys,json,hashlib,datetime,xml.etree.ElementTree as ET
from pathlib import Path
from urllib.request import urlopen,Request
s=Path(sys.argv[1]);o=s/'refs';o.mkdir(parents=True)
def now():return datetime.datetime.now(datetime.timezone.utc).isoformat()
def get(u):
 with urlopen(Request(u,headers={'User-Agent':'DataIntegrityMethods/1.0'}),timeout=30)as f:q=f.read(1250000)
 return q,dict(url=u,utc=now(),sha256=hashlib.sha256(q).hexdigest())
def s1(z):return ''.join(z.itertext())if z is not None else ''
obj=[]
for id in ('14541774/versions/2','15160110/versions/3'):
 try:
  r,t=get('https://api.figshare.com/v2/articles/'+id)
  d=json.loads(r)
  t.update(title=d.get('title'),doi=d.get('doi'),authors=[x['full_name']for x in d.get('authors',[])][:3],published=d.get('published_date'),citation=d.get('citation'),license=d.get('license'),selected=[{n:v[n] for n in ('computed_md5','id','name','size')}for v in d.get('files',[]) if v.get('id')in [27902103,29124876]])
  print(t);obj.append(t)
 except Exception as e: print('metadata unavailable',type(e).__name__)
for id in ['26290572']:
 try:
  r,t=get('https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pubmed&retmode=xml&id='+id)
  d=ET.fromstring(r);a=d.find('.//Article')
  t.update(pmid=s1(d.find('.//PMID')),title=s1(a.find('ArticleTitle')),authors=[s1(x.find('LastName'))+' '+s1(x.find('Initials')) for x in a.findall('AuthorList/Author')],year=s1(a.find('.//PubDate/Year')),doi=s1(d.find(".//ArticleId[@IdType='doi']")),volume=s1(a.find('.//Volume')),journal=s1(a.find('.//ISOAbbreviation')),pages=s1(a.find('.//MedlinePgn')))
  assert id==t['pmid'];print(t);print(s1(a.find('Abstract'))[:1650]);obj.append(t)
 except Exception as e:print('bibliography failure',type(e).__name__)
with (o/'metadata.json').open('x')as f:json.dump(obj,f,indent=2)
