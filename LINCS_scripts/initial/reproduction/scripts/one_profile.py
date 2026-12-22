"""Small independent value check of one selected control, using local bytes only.

Supply the ten items requested by --inventory. Full matrix bytes are optional.
The check uses struct rather than a matrix subsetting routine or notebook.
"""
from pathlib import Path
import sys,hashlib,struct,csv,json,math,gzip,io,argparse
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE))
from verify_sources import S,AUX,need,fetcher,RangeFile,get,sha
U='XPR008_MCF7.311_96H_X1_B35:A22'
ITEM,=[f for f in S['files'] if U in f['profiles']]
VECTOR,=[(l,h,d) for l,h,d,ids in S['ranges'] if ids==[U]]
EXPORT='exports/'+ITEM['url'].rsplit('/',1)[1]
def inventory():
    yield 'auxiliary/geneinfo_beta.txt',AUX['geneinfo_beta.txt'],get('lincs_records.json')['meta'].get('geneinfo_url','https://s3.amazonaws.com/macchiato.clue.io/builds/LINCS2020/geneinfo_beta.txt'),None,None
    yield EXPORT,ITEM['sha256'],ITEM['url'],None,None
    for a,b,h in S['metadata_control']+[VECTOR]:
        yield f'ranges/control/{a:012d}_{b:012d}.bin',h,S['control']['url'],a,b
def run(checked,read_at):
    import h5py
    m=[(a,read_at('control',a,b,d)) for a,b,d in S['metadata_control']]
    stream=RangeFile(S['control']['bytes'],m)
    with h5py.File(stream,'r') as h:
        ds=h['0/DATA/0/matrix']
        need(ds.shape==(188708,12328) and ds.id.get_offset()==6003 and ds.dtype.str=='<f8','Unexpected reference')
        r=[v.decode('ascii') for v in h['0/META/ROW/id'][:]]
        c=[i for i,name in enumerate(h['0/META/COL/id'][:]) if name.decode('ascii')==U]
        need(len(c)==1 and len(set(r))==12328 and len(set(map(int,r)))==12328,'Keys')
        need(VECTOR[0]==6003+8*12328*c[0],'Wrong byte location')
    info=checked('auxiliary/geneinfo_beta.txt',AUX['geneinfo_beta.txt'])
    ann=list(csv.DictReader(io.StringIO(info.decode('utf-8-sig')),delimiter='\t'))
    named={z['gene_id']:z['gene_symbol'] for z in ann}
    need(len(named)==len(ann),'Feature names')
    mat=checked(EXPORT,ITEM['sha256'])
    header,*body=csv.reader(io.StringIO(gzip.decompress(mat).decode('utf-8-sig')),delimiter='\t')
    need([z[0] for z in body]==[named[k] for k in r] and header.count(U)==1,'Labels')
    j=header.index(U)
    y=[float(z[j]) for z in body]
    x=struct.unpack('<12328d',read_at('control',*VECTOR))
    need(all(map(math.isfinite,y)) and all(map(math.isfinite,x)),'Values')
    q=sorted(range(len(r)),key=lambda i:int(r[i]))
    def stats(ix):
        diff=[abs(y[i]-x[k]) for i,k in enumerate(ix)]
        return dict(max_abs=max(diff),outside_tolerance=sum(v>1e-5 for v in diff))
    result=dict(profile=U,values=len(r),labels_match=True,displayed=stats(range(len(r))),numeric=stats(q),
                export_digest=sha(mat),control_index=c[0],source_interval=VECTOR[:2],tolerance=1e-5)
    need(result['displayed']['outside_tolerance']>0 and result['numeric']['outside_tolerance']==0,'Different interpretation')
    print(json.dumps(result,indent=2))
    return result
if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--inventory',action='store_true');ap.add_argument('--input',type=Path)
    opt=ap.parse_args()
    if opt.inventory:
        print('relative_path\tsha256\turl\tstart_inclusive\tend_inclusive')
        for q in inventory():print('\t'.join(str(x) if x is not None else 'NA' for x in q))
    elif opt.input:run(*fetcher(opt.input.resolve()))
    else:ap.error('Use --inventory or --input')
