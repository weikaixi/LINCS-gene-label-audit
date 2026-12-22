"""Numerical audit for LINCS exports and a stored, static Dex-Benchmark notebook display.

This module does not execute external notebook cells. It operates on matrices, file descriptions
and byte readers supplied by the two stand-alone drivers. Python 3.10, numpy and scipy.
"""
import csv, io, re, json, gzip, hashlib, sys, math
from collections import Counter, defaultdict
from html.parser import HTMLParser
from pathlib import Path
import numpy as np
from scipy.stats import rankdata
BASE=Path(__file__).resolve().parents[1]
def sha(b):return hashlib.sha256(b).hexdigest()
def need(x,name):
    if not x:raise ValueError(name)
def checksum(x,expect,what):
    need(sha(x)==expect,'Checksum mismatch in '+what)
    return x
def jread(p):return json.loads(Path(p).read_bytes())
def write(p,x):
    with p.open('x',encoding='utf-8',newline='\n') as f:json.dump(x,f,ensure_ascii=False,sort_keys=True,separators=(',',':'),allow_nan=False);f.write('\n')
def gene_map(data):
    a=jread(BASE/'inputs/lincs_records.json')
    checksum(data,a['meta']['geneinfo_sha256'],'geneinfo')
    tbl=list(csv.DictReader(io.StringIO(data.decode('utf-8-sig')),delimiter='\t'))
    lookup={r['gene_id']:r['gene_symbol'] for r in tbl}
    need(len(lookup)==len(tbl),'Non-unique gene ID')
    return lookup
def parse(body,digest):
    checksum(body,digest,'export')
    a=csv.reader(io.StringIO(gzip.decompress(body).decode('utf-8-sig')),delimiter='\t')
    h=next(a)[1:];rows=list(a)
    need(len(h)==len(set(h)) and len(rows)==12328 and all(len(r)==len(h)+1 for r in rows),'Export dimensions or repeated profiles')
    values=np.asarray([[float(x) if x.strip() and x.strip().lower() not in ('na','nan','null') else np.nan for x in line[1:]] for line in rows],dtype=float)
    return [r[0] for r in rows],h,values
def score(t,c):
    """Scores only. The tie-uncorrected rank sum follows the public method."""
    n,m=t.shape[1],c.shape[1]
    a,b=t.mean(axis=1),c.mean(axis=1)
    ratio=a/(b+.001)+.001
    need(np.all(ratio>0),'Non-positive ratio')
    welch=(a-b)/np.sqrt(t.var(axis=1,ddof=1)/n+c.var(axis=1,ddof=1)/m)
    ranks=rankdata(np.column_stack((t,c)),axis=1,method='average')[:,:n].sum(axis=1)
    rs=(ranks-n*(m+n+1)/2)/np.sqrt(n*m*(n+m+1)/12)
    return {'published_fc_recipe':np.log2(ratio),'welch_t':welch,'wilcoxon_ranksum':rs}
def symbol_matrix(ids,sy,rows):
    """The one symbol with duplicate IDs is averaged before any rounding."""
    labels=np.array([sy[i] for i in ids])
    genes,ix,freq=np.unique(labels,return_index=True,return_counts=True)
    z=np.vstack(rows).T
    out=z[ix,:].copy()
    for j in np.nonzero(freq>1)[0]:out[j,:]=z[labels==genes[j],:].mean(axis=0)
    return genes,out
def extremes(v,k,genes):
    assert np.isfinite(v).all()
    sel=[];ties=[]
    for sign in (-1,1):
        order=np.lexsort((genes,sign*v))
        cut=v[order[k-1]]
        tied=int(np.sum(v==cut));ahead=int(np.sum(sign*v<sign*cut))
        sel.append(set(order[:k].tolist()))
        ties.append((tied,k-ahead,ahead))
    need(not(sel[0]&sel[1]),'Overlapping tails')
    return sel+[sel[0]|sel[1]],ties
def comparison(T,C,S,I,genes):
    out=[];nodes=[];tiecheck=[]
    freq={}
    for name in ['canonical','native']:
        t,c,s,inv=[np.round(x,10) if name=='canonical' else x for x in [T,C,S,I]]
        a,b,d=score(t,c),score(t,s),score(t,inv)
        if name=='canonical':
            need(np.array_equal(s,inv),'Inverse and aligned controls differ after 10-decimal rounding')
        for method in a:
            v,w,z=a[method],b[method],d[method]
            inv_error=float(np.abs(w-z).max())
            if name=='canonical':need(inv_error<=1e-10,'Score mismatch')
            r=float(np.corrcoef(rankdata(v),rankdata(w))[0,1])
            ndiff=int(np.sum(np.sign(v)!=np.sign(w)))
            for k in (25,50,100,200,500):
                x,tx=extremes(v,k,genes);y,ty=extremes(w,k,genes)
                ov=[len(q&t1) for q,t1 in zip(x,y)]
                flipped=len(x[0]&y[1])+len(x[1]&y[0])
                need(sum(ov[:2])+flipped==ov[2],'Intersection accounting')
                out.append([name,method,k,r,ndiff,*ov,flipped,inv_error,int(np.sum(w!=z))])
                if k==100:
                    for side,ties in [('export',tx),('aligned',ty)]:
                        for direction,(nt,nf,ahead) in zip(['upper','lower'],ties):tiecheck.append([name,method,side,direction,ahead,nt,nf,nt-nf])
                    def label(q,j):return 1 if j in q[0] else -1 if j in q[1] else 0
                    for j in sorted(x[2]|y[2]):
                        nodes.append([name,method,str(genes[j]),label(x,j),label(y,j)])
    return dict(scores=out,ties=tiecheck,extremes=nodes,rounding_max=max(float(np.abs(x-np.round(x,10)).max()) for x in [T,C,S,I]))
class StaticTable(HTMLParser):
    def __init__(self):
        super().__init__();self.r=[];self.row=[];self.word='';self.incell=False
    def handle_starttag(self,tag,attrs):
        if tag=='tr':self.row=[]
        if tag in ('td','th'):self.incell=True;self.word=''
    def handle_data(self,data):
        if self.incell:self.word+=data
    def handle_endtag(self,tag):
        if tag in ('td','th'):self.row.append(self.word.strip());self.incell=False
        if tag=='tr':self.r.append(self.row)
def read_display(raw):
    checksum(raw,'49dec18acc22a3680b09c6574a93dad99335ef7c1775036cf3d6fedf9dba731b','notebook')
    cell=json.loads(raw)['cells'][15]
    need('ctrl_expr_df.head()' in ''.join(cell['source']),'Cell expression')
    view=StaticTable()
    view.feed(''.join(cell['outputs'][0]['data']['text/html']))
    cols=view.r[0];data=view.r[-5:];items=[]
    for row in data:
        need(len(row)==len(cols),'Table rows')
        for j,k in enumerate(cols):
            if k not in ('','...','…'):items.append((k,row[0],row[j]))
    need(len(items)==100 and len({(i,g) for i,g,z in items})==100,'Static selection')
    return items
def tests(headers,raw,src):
    """Strictly distinguish a source value, a position, and a gene symbol."""
    rid,meta,files,cat=headers
    pos={q:i for i,q in enumerate(rid)}
    need(len(pos)==len(rid)==12328 and rid==sorted(rid),'Source axis')
    need(len(set(map(int,rid)))==len(rid),'Aliased numbers')
    idx=np.argsort(np.asarray(rid,dtype='int64'))
    inv=np.argsort(idx)
    expected=[meta[j] for j in rid]
    old=cat['old'];cid=cat['cid'];cache={};log=[];sources={}
    for file in files:
        symbols,cols,values=parse(raw(file),file['sha256'])
        need(symbols==expected,'Display label sequence')
        need(set(file['profiles'])<=set(cols),'Header membership')
        for profile in file['profiles']:
            x=values[:,cols.index(profile)]
            if profile in cache:need(np.array_equal(cache[profile],x,equal_nan=True),'Conflicting copies of profile')
            cache[profile]=x
            sources.setdefault(profile,[]).append(file['panel'])
    acc=set();groups={}
    for uid,q in sorted(cache.items()):
        status='missing_local_vector' if uid in cid else 'absent_source_id'
        if uid not in src:
            log.append([uid,'+'.join(sorted(sources[uid])),status,int(np.isfinite(q).sum()),None,None,None,None,None,None,None,None])
            continue
        x=src[uid]
        need(uid in cid and np.isfinite(x).all() and np.isfinite(q).all(),'Source matching')
        a=np.abs(q-x);b=np.abs(q-x[idx])
        typ=('both' if b.max()<=1e-5 else 'displayed') if a.max()<=1e-5 else ('integer' if b.max()<=1e-5 else 'neither')
        sorted_e=float(np.max(np.abs(np.sort(q)-np.sort(x))))
        log.append([uid,'+'.join(sorted(sources[uid])),typ,len(x),float(a.max()),float(b.max()),int(np.sum(a>1e-5)),int(np.sum(b>1e-5)),int(np.sum(a>1e-10)),sorted_e,float(np.sqrt((a*a).mean())),float(np.max(np.abs(q[inv]-x)))])
        acc.add(uid)
    allordered=sorted(acc);wrong=[]
    for u,v in zip(allordered,allordered[1:]+allordered[:1]):
        val=cache[u];ref=src[v]
        wrong.append([u,v,float(np.max(np.abs(ref-val))),float(np.max(np.abs(ref[idx]-val))),int(np.array_equal(src[u],ref))])
    c1=[v for v in allordered if v.startswith('XPR010_MCF7.311_96H_') and 'MF' in sources[v]]
    need(len(c1)==26,'Control selection')
    selected=cat['display']
    display=[]
    for u,sym,d in selected:
        need(expected.count(sym)==1 and u in src,'Display label resolution')
        j=expected.index(sym);d0=float(d);tol=0.5*10**(-len(d.split('.')[1]))+1e-12
        diff=[float(abs(d0-val)) for val in (cache[u][j],src[u][j],src[u][idx[j]])]
        display.append([u,sym,d,tol,*diff,*[int(e<=tol) for e in diff]])
    targets=cat['target']
    tg=sorted(targets)
    need(len(tg)==6 and set(cat['tids'])==set(rid),'Target axes and groups')
    align=np.array([pos[k] for k in cat['tids']])
    def sym(X):return symbol_matrix(cat['tids'],meta,X)
    genes,T=sym([targets[q] for q in tg])
    need(len(genes)==12327,'Symbol grouping')
    C=sym([cache[q][align] for q in c1])[1]
    S=sym([src[q][align] for q in c1])[1]
    I=sym([cache[q][inv][align] for q in c1])[1]
    need(np.allclose(S,I,rtol=0,atol=1e-10),'Inverse permutation')
    stats=comparison(T,C,S,I,genes)
    profiles=np.stack([src[q] for q in allordered])
    p=np.stack([cache[q] for q in allordered])
    corr=float(np.max(np.abs(np.corrcoef(p)-np.corrcoef(profiles))))
    stats.update(display=display,profiles=log,swapped=wrong,targets=cat['tv'],ctr=c1,
       total_permuted=int(np.sum(idx!=np.arange(len(rid)))),correlation_max_change=corr,
       label_axis_sha256=sha(('\n'.join(rid)+'\n').encode()),sorted_mismatch=max(r[9] for r in log if r[5] is not None))
    return stats
