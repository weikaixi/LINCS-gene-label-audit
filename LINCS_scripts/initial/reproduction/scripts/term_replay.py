"""Recheck technical enrichment using an archived library and fixed lists.
No remote calls. All ranks are one-based average ranks, including zero-hit terms.
"""
from pathlib import Path
from collections import Counter
import csv,hashlib,sys,json,math,io,argparse,functools
import numpy as np
from scipy.stats import hypergeom,rankdata
import scipy
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE))
from verify_sources import BASE,sha,need,fetcher,AUX,get
from control_math import write,gene_map
LIB='auxiliary/ChEA_2022.gmt'
URL='https://maayanlab.cloud/Enrichr/geneSetLibrary?mode=text&libraryName=ChEA_2022'
DIGEST='10bb67c257920405dab7e5b6c34bb86795937e1bc1362f43f58e83e8e5980a78'

@functools.lru_cache(maxsize=None)
def exact(N,t,q,k):
    lo=max(0,q-(N-t))
    if k<=lo:return math.comb(N,q)
    # Subtract the lower tail when it is shorter. Use integers throughout.
    if k-lo<min(t,q)-k+1:
        return math.comb(N,q)-sum(math.comb(t,i)*math.comb(N-t,q-i) for i in range(lo,k))
    return sum(math.comb(t,i)*math.comb(N-t,q-i) for i in range(k,min(t,q)+1))
def main(checked,dest,tables):
    dest.mkdir(exist_ok=False,parents=True)
    lib=checked(LIB,DIGEST);terms={}
    for line in lib.decode('utf-8-sig').splitlines():
        p=line.split('\t');name=p[0]
        members=set(k for k in p[2:] if k)
        need(name not in terms and bool(members),'Empty or repeated term')
        terms[name]=members
    T=sorted(terms)
    names=[v for v in T if v.split('_')[0].split(' ')[0]=='NR1I2']
    need(len(T)==757 and names==['NR1I2 20693526 ChIP-Seq LIVER Mouse'],'Unexpected library')
    focal=T.index(names[0])
    S=gene_map(checked('auxiliary/geneinfo_beta.txt',AUX['geneinfo_beta.txt']))
    n=12327
    universe=set(S.values())
    need(len(S)==12328 and len(universe)==n,'Assayed symbols')
    f,=tables.glob('S22_*.csv')
    with f.open(encoding='utf-8-sig',newline='')as fp:recs=list(csv.DictReader(fp))
    need(all(r['symbol'] in universe for r in recs),'Query membership')
    out=[];ranges=[];largest=0.;moves=0
    for bg,N in [('fixed',20000),('assayed',n)]:
        gs=[terms[name] if bg=='fixed' else terms[name]&universe for name in T]
        sizes=np.array([len(g) for g in gs])
        need(max(sizes)<=N,'Term size')
        for prec in ['canonical','native']:
            for method in ['ratio','Welch','rank sum']:
                focus=[z for z in recs if z['method']==method and z['precision']==prec]
                for assignment in ['displayed','source']:
                    left={z['symbol']for z in focus if z[assignment]=='1'}
                    right={z['symbol']for z in focus if z[assignment]=='-1'}
                    need(len(left)==len(right)==100 and not left&right,'Query sizes')
                    for name,Q in [('upper',left),('lower',right),('combined',left|right)]:
                        q=len(Q);hits=np.array([len(g&Q) for g in gs])
                        sf=hypergeom.sf(hits-1,N,sizes,q)
                        need(np.isfinite(sf).all(),'Invalid upper-tail probability')
                        rr=rankdata(sf,method='average')
                        exacts=[exact(N,int(t),q,int(k))for t,k in zip(sizes,hits)]
                        scale=math.comb(N,q)
                        delta=max(abs(z/scale-p) for z,p in zip(exacts,sf))
                        largest=max(float(delta),largest)
                        v=exacts[focal]
                        first=1+sum(z<v for z in exacts);last=sum(z<=v for z in exacts)
                        mid=(first+last)/2;fmid=float(rr[focal])
                        moves+=int(mid!=fmid)
                        out.append([prec,bg,N,method,assignment,name,q,int(sizes[focal]),int(hits[focal]),
                            float(sf[focal]),fmid,first,last,mid,len(T)])
    def table(name,keys,items):
        with (dest/(name+'.csv')).open('x',encoding='utf-8',newline='') as fp:
            w=csv.writer(fp,lineterminator='\n');w.writerow(keys.split());w.writerows(items)
    table('term_ranks','precision background N method assignment query query_size term_size hits tail_score rank_float first_exact last_exact rank_exact terms',out)
    table('term_input','path sha256 bytes url library_terms focal_set',[[LIB,DIGEST,len(lib),URL,len(terms),names[0]]])
    res=dict(script=sha(Path(__file__).read_bytes()),historical_library=DIGEST,names_sha256=sha(('\n'.join(T)+'\n').encode()),
              lists_sha256=sha(f.read_bytes()),largest_abs_tail_difference=largest,exact_vs_numerical_rank_disagreements=moves,rows=len(out),
              files={p.name:sha(p.read_bytes())for p in dest.glob('*.csv')},numpy=np.__version__,python=sys.version.split()[0],scipy=scipy.__version__)
    write(dest/'term_checks.json',res)
    print('Term comparisons',len(out),'integer rank discrepancies',moves,'maximum absolute probability difference',largest)
if __name__=='__main__':
    a=argparse.ArgumentParser(description=__doc__)
    a.add_argument('--input',required=True,type=Path);a.add_argument('--out',required=True,type=Path)
    p=a.parse_args();src=p.input.resolve();dest=p.out.resolve()
    need(dest!=src and not dest.is_relative_to(src) and not dest.is_relative_to(BASE/'inputs'),'Fresh output required')
    main(fetcher(src)[0],dest,BASE/'outputs')
