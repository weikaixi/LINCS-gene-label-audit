"""Reproducible, read-only rendering of aggregate observations. Python 3, matplotlib, numpy and Pillow.
Run run_all.py first. No network dependencies at run time.
The 178 mm artboard is set inside the journal's page width.
"""
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle
from matplotlib.ticker import FixedLocator,FuncFormatter
from matplotlib import font_manager
import numpy as np
import csv, json, os, sys, argparse
from datetime import datetime, timezone

os.environ.setdefault('SOURCE_DATE_EPOCH','1797552000')
matplotlib.rcParams.update({
    'font.family':'sans-serif','font.sans-serif':['Arial','Helvetica','DejaVu Sans'],
    'font.size':7.4,'axes.labelsize':7.5,'axes.titlesize':8.1,'xtick.labelsize':7.1,'ytick.labelsize':7.1,
    'axes.spines.right':False,'axes.spines.top':False,'axes.linewidth':.6,'legend.frameon':False,
    'svg.fonttype':'none','pdf.fonttype':42,'ps.fonttype':42,'svg.hashsalt':'export-order',
    'axes.unicode_minus':True,'figure.facecolor':'white','savefig.facecolor':'white',
    'xtick.major.size':2.2,'ytick.major.size':2.2,'xtick.major.width':.6,'ytick.major.width':.6,
    'axes.edgecolor':'#6A7B86','text.color':'#122D40','axes.labelcolor':'#223D50',
    'xtick.color':'#30495A','ytick.color':'#30495A','lines.solid_capstyle':'round'
})
argp=argparse.ArgumentParser(description=__doc__)
argp.add_argument('--out',required=True,type=Path)
argp.add_argument('--tables',type=Path,default=Path(__file__).resolve().parents[1]/'outputs')
argp.add_argument('--matching',type=Path,default=Path(__file__).resolve().parents[2]/'supplement'/'Row_matching')
argp.add_argument('--scores',type=Path,default=Path(__file__).resolve().parents[2]/'supplement'/'Archived_scores')
argp.add_argument('--panel',type=Path,default=Path(__file__).resolve().parents[2]/'supplement'/'Calibration')
argp.add_argument('--plates',type=Path,default=Path(__file__).resolve().parents[2]/'supplement'/'Plate_sensitivity')
argp.add_argument('--proof-only',action='store_true')
args=argp.parse_args()
dst=args.out
dst.mkdir(exist_ok=True,parents=True)
if any(dst.iterdir()):raise SystemExit('Choose a new, empty figures directory')
W=178
navy='#173D56';teal='#00786E';rust='#B04D27';slate='#566C7C';steel='#417B9E';faint='#EAF1F4';gray='#B7C7CF';ink='#142F43'
def inp(num):
    fn,=args.tables.glob('S%02d_*.csv'%num)
    with fn.open(encoding='utf-8-sig',newline='') as h:
        return list(csv.DictReader(h))
def cfig(height):
    return plt.figure(figsize=(7.0078740157480315,height/25.4),dpi=300)
def label(f,x,y,txt,size=7.6,**kw):
    d=dict(ha='left',va='center',color=ink,fontsize=size)
    d.update(kw);return f.text(x,y,txt,**d)
def panel(f,x,y,id,t):
    label(f,x,y,id,9.3,color='#101C29',weight='bold')
    label(f,x+.031,y,t,8.35,weight='bold')
def rule(f,x,y,X,Y=None,color=gray,lw=.6):
    f.add_artist(Line2D([x,X],[y,y if Y is None else Y],lw=lw,transform=f.transFigure,color=color,solid_capstyle='butt'))
def rect(f,x,y,w,h,c,ec='none',lw=0,z=-1):
    f.add_artist(Rectangle((x,y),w,h,facecolor=c,edgecolor=ec,lw=lw,transform=f.transFigure,zorder=z))
def base(a):
    for k in ['left','right','top']:a.spines[k].set_visible(False)
    a.tick_params(axis='y',length=0,pad=5)
    a.set_axisbelow(True)
    a.grid(axis='x',color='#DDE7EB',lw=.53)
def save(f,name):
    f.canvas.draw()
    rr=f.canvas.get_renderer()
    for artist in f.findobj(matplotlib.text.Text):
        if artist.get_visible() and artist.get_text():
            bb=artist.get_window_extent(rr)
            if bb.x0<-1 or bb.x1>f.bbox.width+1 or bb.y0<-1 or bb.y1>f.bbox.height+1:
                print('Check artboard',name,artist.get_text(),[round(bb.x0),round(bb.x1),round(bb.y0),round(bb.y1)])
    f.savefig(dst/(name+'.png'),dpi=300)
    f.savefig(dst/(name+'.pdf'),metadata={'Creator':'matplotlib','CreationDate':datetime(2026,12,18,tzinfo=timezone.utc)})
    f.savefig(dst/(name+'.svg'),metadata={'Date':'2026-12-18'})
    if not args.proof_only:
        f.savefig(dst/(name+'.tiff'),dpi=600,pil_kwargs={'compression':'tiff_lzw'})
    plt.close(f)
    print(name,'complete')

from matplotlib.colors import LinearSegmentedColormap, LogNorm
from matplotlib.cm import ScalarMappable
import matplotlib.transforms as transforms
from collections import Counter
import math
def log_scale(f,axinfo,cm,norm,values,labels,title):
    c=f.add_axes(axinfo)
    bar=f.colorbar(ScalarMappable(norm=norm,cmap=cm),cax=c,orientation='horizontal')
    bar.set_ticks(values);bar.set_ticklabels(labels);c.minorticks_off();bar.outline.set_visible(False)
    c.tick_params(axis='x',length=1.8,pad=2)
    c.set_title(title,pad=4,fontsize=7.5)
def fig1():
    f=cfig(106)
    z=inp(28)
    cm=LinearSegmentedColormap.from_list('bins',['#BEDDE0','#6BBCBA','#168D8A','#155E71','#103451'])
    nb=max(int(v['count']) for v in z)
    norm=LogNorm(vmin=1,vmax=nb)
    for i,(tag,title) in enumerate([('source','Using the displayed gene labels'),('numeric','Using the integer order of gene IDs')]):
        panel(f,.007+i*.495,.95,'ab'[i],title)
        X=np.zeros((60,60),int)
        for v in z:
            if v['reference']!=tag:continue
            u,w=map(float,(v['x_center'],v['y_center']))
            X[int(w*4),int(u*4)]=int(v['count'])
        assert X.sum()==12328
        a=f.add_axes([.070+.496*i,.257,.388,.651])
        a.set_aspect('equal')
        a.pcolormesh(np.linspace(0,15,61),np.linspace(0,15,61),np.ma.masked_equal(X,0),cmap=cm,norm=norm,edgecolors='none')
        a.plot([0,15],[0,15],ls=(0,(3,3)),color=rust,lw=.8)
        a.set(xticks=np.arange(0,16,3),yticks=np.arange(0,16,3),xlim=(0,15),ylim=(0,15),xlabel='Reference expression',ylabel='Exported expression')
        assert np.all(X>=0)
    log_scale(f,[.27,.077,.46,.023],cm,norm,[1,5,20,100,nb],['1','5','20','100',str(nb)],'Gene count per bin')
    save(f,'Figure_1')
def fig2():
    f=cfig(102)
    panel(f,.005,.945,'a','Comparison with the reference matrix')
    panel(f,.57,.945,'b','Entries above tolerance per control')
    a=f.add_axes([.085,.170,.425,.70])
    g=[x for x in inp(4) if x['state']=='integer']
    assert len(g)==302
    for dat,col,mk,sz,al in [(inp(10),gray,'o',10,.80),(g,teal,'o',13,.58),(inp(11),rust,'D',15,.9)]:
        a.scatter([float(x['max_displayed']) for x in dat],[float(x['max_integer']) for x in dat],s=sz,marker=mk,color=col,lw=.25,edgecolors='white',alpha=al,zorder=3)
    a.set(xlim=(-.48,15.2),ylim=(-.48,15.2),xticks=range(0,16,3),yticks=range(0,16,3),xlabel='Maximum error at displayed labels',ylabel='Maximum error in integer order')
    a.set_axisbelow(True);a.grid(color=faint,lw=.55)
    a.annotate('Knockout exports\n6 profiles',xy=(.18,11.44),xytext=(1.15,12.1),ha='left',va='center',color=rust,arrowprops=dict(arrowstyle='-',lw=.62,color=rust))
    a.annotate('Wrong profile ID\n302 comparisons',xy=(11.4,8.5),xytext=(6.1,6.7),ha='center',va='center',color=slate,arrowprops=dict(arrowstyle='-',lw=.65,color=slate))
    a.annotate('Control exports\n302 profiles',xy=(11.4,.17),xytext=(8.0,2.6),ha='center',va='center',color=teal,arrowprops=dict(arrowstyle='-',lw=.65,color=teal))
    b=f.add_axes([.663,.56,.317,.297]);base(b)
    freq=Counter(int(x['n_displayed']) for x in g)
    b.barh(np.arange(4),[freq[k] for k in range(12325,12329)],height=.58,color=navy)
    b.set(xlim=(0,264),ylim=(-.56,3.55),yticks=range(4),yticklabels=[f'{k:,}' for k in range(12325,12329)],xticks=[0,50,100,150,200,250],xlabel='Control profiles')
    for j,k in enumerate(range(12325,12329)): b.text(freq[k]+5,j,str(freq[k]),ha='left',va='center',size=7.25)
    panel(f,.57,.374,'c','Agreement within the tolerance')
    c=f.add_axes([.675,.165,.304,.144]);base(c)
    z=inp(8)
    q=[sum(r['exact']==str(i) for r in z) for i in [0,1]]
    c.barh([0,1],q,height=.55,color=[steel,teal])
    c.set(xlim=(0,88),ylim=(-.55,1.55),yticks=[0,1],yticklabels=['Near match','Exact tie'],xticks=[0,20,40,60,80],xlabel='Gene–profile entries')
    for j,d in enumerate(q):c.text(d+2,j,str(d),ha='left',va='center',size=7.2)
    save(f,'Figure_2')
def fig4():
    f=cfig(99)
    data=inp(18)
    genes=list(dict.fromkeys(r['symbol'] for r in data))
    cols=list(dict.fromkeys(r['profile'] for r in data))
    assert len(genes)==5 and len(cols)==20
    D={(r['symbol'],r['profile']):r for r in data}
    cm=LinearSegmentedColormap.from_list('ratio',['#DEEAEF','#92BCCA','#397F9D','#163C5B'])
    E=np.array([[float(D[g,s]['error_displayed']) for s in cols] for g in genes])
    assert E.min()>.0001
    norm=LogNorm(vmin=.001,vmax=12)
    panel(f,.005,.945,'a','Absolute error at each displayed gene and profile')
    a=f.add_axes([.094,.561,.893,.269])
    a.pcolormesh(np.arange(21),np.arange(6),E,cmap=cm,norm=norm,edgecolors='white',linewidth=.75)
    a.set(yticks=np.arange(5)+.5,yticklabels=genes,xticks=np.arange(20)+.5,xticklabels=range(1,21),xlim=(0,20),ylim=(5,0))
    a.tick_params(axis='both',length=0,pad=2)
    for sp in a.spines.values():sp.set_visible(False)
    a.axvline(10,lw=2.1,color='white',zorder=10)
    for i,group in enumerate(['A375','YAPC']):
        label(f,.317+i*.446,.862,group,7.7,color=navy,ha='center',weight='bold')
    log_scale(f,[.16,.403,.76,.019],cm,norm,[.001,.01,.1,1,12],['0.001','0.01','0.1','1','12'],'Absolute difference from reference expression')
    panel(f,.005,.288,'b','Residuals relative to the rounding tolerance')
    b=f.add_axes([.196,.094,.779,.141])
    for j,(tag,col) in enumerate([('integer',teal),('export',steel),('displayed',rust)]):
        u=np.array([float(r['error_'+tag])/float(r['tolerance']) for r in data])
        assert u.min()>=0
        b.scatter(u,np.repeat(j,len(u)),s=7,alpha=.60,linewidths=.12,color=col,edgecolors='white')
    b.set_xscale('symlog',linthresh=1,linscale=2.3);b.set_xlim(-.055,2e8)
    b.axvline(1,lw=.8,color=slate,ls=(0,(3,2)))
    b.set(ylim=(-.48,2.52),yticks=[0,1,2],yticklabels=['Integer order','Export file','Displayed label'],xticks=[0,.5,1,1e2,1e4,1e6,1e8],xticklabels=['0','0.5','1','100','10⁴','10⁶','10⁸'])
    b.tick_params(axis='y',length=0);b.spines['left'].set_visible(False)
    b.text(1.43,.91,'Tolerance',color=slate,size=7,ha='left',va='center')
    save(f,'Figure_4')

def matched_rows():
    files=[r for r in inp(15) if r['subset']=='all' and r['genes']=='block']
    order=sorted({r['batch'] for r in files})
    return order,files
def fig5():
    f=cfig(109)
    bt,F=matched_rows()
    Z={r['file_key']:r for r in inp(16) if r['subset']=='all' and r['genes']=='block' and r['k']=='100'}
    assert len(Z)==len(F)==27 and len(bt)==11
    panel(f,.007,.948,'a','Target–control similarity')
    panel(f,.502,.948,'b','Overlap among the 100 strongest changes')
    a=f.add_axes([.103,.155,.352,.682]);b=f.add_axes([.626,.155,.351,.682])
    for h in [a,b]:
        base(h);h.set_yticks(range(11),[q[:6] for q in bt]);h.set_ylim(10.65,-.65)
        for i in range(0,11,2):h.axhspan(i-.5,i+.5,color='#F4F7F9',zorder=-3)
    a.set(xlim=(-.13,1.055),xticks=[0,.25,.5,.75,1],xlabel='Spearman correlation')
    with (args.panel/'panel_files.csv').open(encoding='utf-8-sig',newline='')as fp:
        ref={(u['batch'],u['target'],u['well']):u for u in csv.DictReader(fp)if u['features']=='block'}
    wells={r['file_key']:r['profile'].rsplit(':',1)[1] for r in inp(12)}
    assert len(ref)==len(wells)==27
    assert max(float(u['q975'])for u in ref.values())<20
    b.set(xlim=(0,20),xticks=[0,5,10,15,20],xlabel='Genes shared by lists of 100')
    for i,tag in enumerate(bt):
        rows=[z for z in F if z['batch']==tag];y=np.arange(len(rows))-(len(rows)-1)/2.
        y=i+y*min(.25,.91/len(rows))
        for off,x in zip(y,rows):
            l=float(x['rho_displayed']);r=float(x['rho_source'])
            a.plot([l,r],[off,off],color=gray,lw=.6)
            a.scatter([l],[off],s=11.5,color=rust,marker='D',edgecolor='white',linewidth=.25,zorder=3)
            a.scatter([r],[off],s=13,color=teal,marker='o',edgecolor='white',linewidth=.25,zorder=3)
            v=ref[x['batch'],x['target'],wells[x['file_key']]]
            assert int(v['observed'])==int(Z[x['file_key']]['overlap'])
            q0,q,q1=[float(v[key])for key in ('q025','median','q975')]
            b.plot([q0,q1],[off,off],lw=1.2,color='#8FB3C8',zorder=1)
            b.plot([q],[off],marker='|',ms=4.2,mew=.92,color=steel,zorder=2)
            b.scatter([int(v['observed'])],[off],s=13,color=navy,marker='o',edgecolor='white',linewidth=.25,zorder=3)
    for x,mk,col,txt in [(.114,'D',rust,'Displayed'),(.291,'o',teal,'Aligned'),(.613,'o',navy,'Observed')]:
        f.add_artist(Line2D([x],[.875],ms=4.2,marker=mk,color=col,transform=f.transFigure));label(f,x+.018,.875,txt,7.3)
    f.add_artist(Line2D([.739,.78],[.875,.875],color='#8FB3C8',lw=1.3,transform=f.transFigure))
    f.add_artist(Line2D([.7595],[.875],marker='|',ms=4.2,mew=.92,color=steel,transform=f.transFigure))
    label(f,.79,.875,'Permutation median, 95% range',6.9)
    save(f,'Figure_6')
def fig6():
    f=cfig(121)
    panel(f,.005,.953,'a','Overlap of the two extreme tails before and after alignment')
    X=[d for d in inp(20) if d['precision']=='canonical' and d['method']!='rank sum' and d['k']=='100']
    for i,v in enumerate(X):
        assert v['method']==['ratio','Welch'][i]
        x0=.098+i*.481
        label(f,x0+.16,.887,['Ratio score','Welch statistic'][i],8,ha='center',weight='bold')
        a=f.add_axes([x0,.655,.32,.187])
        a.set_xlim(0,10);a.set_ylim(4,0);a.axis('off')
        # Eight bands of 25 cells. One cell corresponds to one symbol.
        h=int(v['upper']);l=int(v['lower']);o=int(v['opposite'])
        cols=[navy]*h+[teal]*l+[rust]*o+[faint]*(200-h-l-o)
        for j,c in enumerate(cols):
            a.add_patch(Rectangle(((j%25)*.4,(j//25)*.5),.36,.448,facecolor=c,edgecolor='none'))
        label(f,x0+.16,.621,f"{int(v['pooled'])} of 200 retained",8,ha='center',weight='bold')
    for x,c,t in [(.044,navy,'Upper in both'),(.26,teal,'Lower in both'),(.476,rust,'Opposite tails'),(.69,faint,'Outside the aligned tails')]:
        rect(f,x,.557,.015,.022,c);label(f,x+.024,.568,t,7.4)
    panel(f,.005,.491,'b','Overlap under alternative control comparisons')
    Z=inp(24)
    for i,method in enumerate(['ratio','welch']):
        a=f.add_axes([.149+i*.475,.141,.327,.282]);base(a)
        for j,(tag,c) in enumerate([('permuted',rust),('split',teal)]):
            y=[int(d['pooled']) for d in Z if d['method']==method and d['design']==tag]
            freq=Counter(y);h=max(freq.values())
            xx=np.arange(min(y)-1,max(y)+2)
            v=np.array([freq[k] for k in xx],float)
            a.fill_between(xx,j-.35*v/h,j+.35*v/h,color=c,alpha=.72,step='mid',lw=0)
            a.plot([min(y),max(y)],[j,j],lw=.64,color=c)
            a.scatter([np.median(y)],[j],color=ink,edgecolor='white',linewidths=.5,s=18,zorder=5)
        obs=int(next(d['pooled'] for d in Z if d['method']==method and d['design']=='observed'))
        a.axvline(obs,ls=(0,(3,2)),lw=1,color=navy)
        a.set(xlim=(-3,111),ylim=(-.52,1.58),xticks=[0,25,50,75,100],yticks=[0,1],yticklabels=['Permuted','Split files'],xlabel='Shared symbols out of 200')
        a.set_title(['Ratio score','Welch statistic'][i],size=7.65,pad=3)
    label(f,.50,.032,'Dashed line, observed overlap        Dot, median        Height, relative frequency scaled to each peak',7.25,ha='center',color=slate)
    save(f,'Figure_7')
def sup1():
    f=cfig(98)
    panel(f,.005,.944,'a','All target profiles and metadata restriction')
    panel(f,.52,.944,'b','Landmarks in the reference block')
    rows=inp(16)
    for i,(tag,k,cap,ticks) in enumerate([('block',100,16,[0,4,8,12,16]),('block_landmarks',20,5,[0,1,2,3,4,5])]):
        a=f.add_axes([.092+.493*i,.186,.376,.671]);base(a)
        pairs=[]
        for t in ['all','eligible']:
            pairs.append({d['file_key']:int(d['overlap']) for d in rows if d['genes']==tag and d['subset']==t and int(d['k'])==k})
        assert set(pairs[0])==set(pairs[1]) and len(pairs[0])==27
        freq=Counter((x,pairs[1][s]) for s,x in pairs[0].items())
        a.plot([0,cap],[0,cap],color=gray,ls=(0,(3,2)),lw=.8,zorder=-1)
        for (u,v),cnt in sorted(freq.items()):
            a.scatter([u],[v],s=48+32*cnt,marker='o',color=teal if v>u else rust if u>v else navy,lw=.4,edgecolor='white')
            a.text(u,v,str(cnt),color='white',va='center',ha='center',size=6.9,weight='bold')
        a.set(xticks=ticks,yticks=ticks,xlim=(-cap*.075,cap*1.075),ylim=(-cap*.075,cap*1.075),xlabel=f'Retained out of {k} with all profiles',ylabel='Retained after restriction')
        a.grid(axis='y',color=faint,lw=.5)
    label(f,.50,.042,'Numbers inside circles give file counts. The dashed line marks equal retention.',7.3,color=slate,ha='center')
    save(f,'Supplementary_Figure_1')
def sup2():
    f=cfig(104)
    panel(f,.005,.95,'a','Dependence on tail size')
    panel(f,.515,.95,'b','Ties at rank 100 for rank sums')
    a=f.add_axes([.093,.175,.365,.625])
    for mk,col,key in [('o',navy,'ratio'),('D',teal,'Welch'),('s',rust,'rank sum')]:
        vals=[r for r in inp(20) if r['method']==key and r['precision']=='canonical']
        a.plot([int(r['k']) for r in vals],[50*int(r['pooled'])/int(r['k']) for r in vals],lw=1.1,color=col,marker=mk,ms=4.3,mec='white',mew=.35,label=key.capitalize())
    if not 0 < min(int(r['k']) for r in inp(20)):raise ValueError('Invalid tail size')
    a.set_xscale('log');a.set(xticks=[25,50,100,200,500],xticklabels=['25','50','100','200','500'],ylim=(-1.5,37),yticks=[0,10,20,30],xlabel='Symbols per tail',ylabel='Retained symbols (%)')
    a.minorticks_off();a.set_axisbelow(True);a.grid(axis='y',color=faint,lw=.6)
    a.legend(loc='lower left',bbox_to_anchor=(-.05,1.005),ncol=3,fontsize=7.0,columnspacing=.7,handlelength=1.4,handletextpad=.3)
    b=f.add_axes([.668,.175,.299,.625]);base(b)
    rows=[r for r in inp(21) if r['precision']=='canonical' and r['method']=='rank sum']
    vals=[int(d['tied']) for d in rows]
    if not 0 < min(vals):raise ValueError('Invalid tie count')
    b.set_xscale('log');b.minorticks_off()
    for j,q in enumerate(vals):
        b.plot([1,q],[j,j],color=gray,lw=1.15)
        b.scatter([q],[j],s=24,c=rust if j<2 else teal)
        b.text(q*.73 if j<2 else q*1.38,j,f'{q:,}',ha='right' if j<2 else 'left',va='center',fontsize=7.4,bbox={'facecolor':'white','alpha':.98,'edgecolor':'none','pad':.4})
    b.set(ylim=(3.6,-.6),xlim=(1,11000),xticks=[1,10,100,1000,10000],xticklabels=['1','10','100','1,000','10,000'],yticks=range(4),yticklabels=['Displayed, high','Displayed, low','Aligned, high','Aligned, low'],xlabel='Symbols tied at the cutoff')
    b.text(.5,1.06,'Upper and lower tails',transform=b.transAxes,ha='center',size=7.4)
    save(f,'Supplementary_Figure_2')


def fig3():
    def read(name):
        with (args.matching/(name+'.csv')).open(encoding='utf-8-sig',newline='') as h:
            return list(csv.DictReader(h))
    f=cfig(109)
    x=[q for q in read('identification') if q['dataset']=='control']
    B=[q for q in read('batches') if q['dataset'].startswith('XPR')]
    pos=read('positions')
    assert len(B)==11 and len(pos)==12328
    panel(f,.007,.947,'a','Row positions from 24 paired profiles')
    panel(f,.547,.947,'b','Ambiguity as profiles accumulate')
    a=f.add_axes([.104,.167,.386,.682])
    u=[int(r['zero_based_export'])+1 for r in pos if int(r['control_source'])>=0]
    v=[int(r['control_source'])+1 for r in pos if int(r['control_source'])>=0]
    a.scatter(u,v,c=teal,s=.65,marker='o',lw=0)
    a.plot([0,12328],[0,12328],color=rust,lw=.7,ls=(0,(4,4)))
    tk=[1,3000,6000,9000,12328];lt=['1','3,000','6,000','9,000','12,328']
    a.set(xlim=(0,12450),ylim=(0,12450),xticks=tk,yticks=tk,xticklabels=lt,yticklabels=lt,xlabel='Position in the export',ylabel='Inferred position in the reference')
    b=f.add_axes([.625,.627,.345,.224])
    z=np.arange(len(x));vals=[int(r['multiple']) for r in x]
    b.plot(z,vals,lw=1,color=navy,marker='o',ms=4.4,mec='white',mew=.3)
    if not 0 < min(vals):raise ValueError('Unresolved count must be positive for the logarithmic axis')
    b.set_yscale('log')
    b.set(xlim=(-.28,5.25),ylim=(1,9800),xticks=z,xticklabels=[r['anchors'] for r in x],yticks=[1,10,100,1000],yticklabels=['1','10','100','1,000'],xlabel='Anchor profiles in XPR008')
    b.minorticks_off()
    for j,w in enumerate(vals):
        b.annotate(f'{w:,}',(j,w),xytext=(4 if j==0 else 0,4.2),textcoords='offset points',ha='left' if not j else 'center',size=7.1,va='bottom')
    label(f,.555,.724,'Unresolved rows',7.4,rotation=90,ha='center')
    panel(f,.547,.457,'c','Unresolved rows by anchor batch')
    c=f.add_axes([.625,.182,.345,.200])
    vs=[int(r['unresolved']) for r in B]
    c.bar(np.arange(11),vs,width=.56,color=steel,linewidth=0)
    c.scatter([j for j,t in enumerate(vs) if t==0],[0]*sum(t==0 for t in vs),s=9,color=teal,zorder=3)
    c.set(xlim=(-.6,10.6),ylim=(-.37,5.45),yticks=[0,1,2,3,4,5],xticks=range(11),xticklabels=[q['dataset'][3:6] for q in B],xlabel='MCF7 batch number')
    c.tick_params(axis='x',labelsize=6.9)
    label(f,.575,.285,'Unresolved rows',7.4,rotation=90,ha='center')
    save(f,'Figure_3')

def scores():
    def read(name):
        with (args.scores/(name+'.csv')).open(encoding='utf-8-sig',newline='') as h:
            return [r for r in csv.DictReader(h) if r['precision']=='native']
    cells=read('visible_scores')
    wells=read('well_subsets')
    assert len(cells)==30 and len(wells)==3066
    assert all(float(r['displayed_error'])<=float(r['tolerance'])<float(r['aligned_error']) for r in cells)
    f=cfig(109)
    xleft=[.106,.406,.706]
    for i,(marker,col,txt) in enumerate([('D',rust,'Printed in the archive'),('o',teal,'Recomputed with aligned controls')]):
        x=[.267,.498][i]
        f.add_artist(Line2D([x],[.951],ms=4.2,marker=marker,color=col,transform=f.transFigure))
        label(f,x+.015,.951,txt,7.5)
    keys=[('FC','Ratio score',(-1.36,.63),[-1.2,-.8,-.4,0,.4]),
          ('TTEST','Welch statistic',(-39,17.4),[-35,-25,-15,-5,5,15]),
          ('RANKSUM','Rank-sum statistic',(-4.3,4.35),[-4,-2,0,2,4])]
    for k,(key,title,lims,xt) in enumerate(keys):
        p=xleft[k]
        panel(f,p-.021,.874,'abc'[k],title)
        a=f.add_axes([p,.373,.260,.45])
        z=[r for r in cells if r['method']==key]
        nm=[r['symbol'] for r in z]
        if k==0:names=nm
        assert nm==names and len(nm)==10
        a.set(xlim=lims,xticks=xt,ylim=(9.55,-.55),yticks=list(range(10)),yticklabels=nm if not k else [])
        base(a)
        a.grid(False)
        a.axvline(0,color=slate,ls=(0,(2,2)),lw=.65,zorder=1)
        for j,r in enumerate(z):
            if j%2==0:a.axhspan(j-.5,j+.5,facecolor='#F1F5F7',lw=0,zorder=0)
            x=float(r['printed'])
            y=float(r['aligned_score'])
            a.plot([x,y],[j,j],color='#7C939F',lw=1,zorder=2)
            a.plot(x,j,marker='D',ms=4.6,color=rust,mec='white',mew=.35,zorder=3)
            a.plot(y,j,marker='o',ms=4.5,color=teal,mec='white',mew=.4,zorder=4)
    panel(f,.008,.256,'d','Error relative to printing tolerance')
    b=f.add_axes([.136,.081,.345,.115])
    for j,(tag,col) in enumerate([('aligned',teal),('displayed',rust)]):
        u=np.array([float(r[tag+'_error'])/float(r['tolerance'])for r in cells])
        b.scatter(u,[j]*len(u),s=9,color=col,linewidths=.19,edgecolors='white',alpha=.71)
    b.set_xscale('symlog',linthresh=1,linscale=2.8);b.set_xlim(-.09,2e8)
    b.axvline(1,lw=.7,color=slate,ls=(0,(3,2)))
    b.set(ylim=(-.53,1.53),yticks=[0,1],yticklabels=['Aligned','Displayed'],xticks=[0,1,1e2,1e4,1e6,1e8],xticklabels=['0','1','100','10⁴','10⁶','10⁸'])
    b.tick_params(axis='y',length=0);b.spines['left'].set_visible(False)
    panel(f,.516,.256,'e','Number of file subsets by score agreement')
    m=[.546,.749,.848,.948]
    cs=['Controls','0 of 30','1 of 30','30 of 30']
    for ix,u in enumerate(cs):label(f,m[ix],.198,u,7.2,weight='bold',ha='left' if not ix else 'center')
    rule(f,.541,.168,.989,color=gray)
    for iy,(v,name) in enumerate([('displayed','Displayed'),('aligned','Aligned')]):
        t=[int(j['total']) for j in wells if j['order']==v]
        assert set(t)<={0,1,30} and len(t)==1533
        for ix,u in enumerate([name]+[f'{t.count(q):,}' for q in (0,1,30)]):
            label(f,m[ix],.127-iy*.064,u,7.6,ha='left' if not ix else 'center',color=(ink if ix!=3 or iy else rust),weight=('bold' if ix==3 and not iy else 'normal'))
    rule(f,.541,.024,.989,color=gray)
    save(f,'Figure_5')
def sup3():
    f=cfig(109)
    def read(name):
        with (args.plates/(name+'.csv')).open(encoding='utf-8-sig',newline='')as fp:return list(csv.DictReader(fp))
    r=read('plate_scores');W=read('rna_records')
    profiles=[t for t in W if t['rna_plate'].startswith('XPR010_')and t['panel'] in ('MF','TR')]
    plate=sorted({v['rna_plate']for v in profiles})
    ctrl=sorted({v['coordinate']for v in profiles if v['panel']=='MF'})
    tr=sorted({v['coordinate']for v in profiles if v['panel']=='TR'})
    assert len(profiles)==32 and len(ctrl)==9 and tr==['F08','F24']
    panel(f,.007,.956,'a','MCF7 batch XPR010 at 96 h')
    a=f.add_axes([.139,.651,.835,.189])
    a.set(xlim=(-.5,10.5),ylim=(2.5,-.5),xticks=range(11),xticklabels=tr+ctrl,yticks=range(3),yticklabels=[z.rsplit('_',1)[1]for z in plate])
    for j,p in enumerate(plate):
        for i,k in enumerate(tr+ctrl):
            z=[q for q in profiles if q['rna_plate']==p and q['coordinate']==k]
            assert len(z)<=1
            color=rust if i<2 else teal
            if z:a.add_patch(Rectangle((i-.461,j-.418),.922,.836,color=color,lw=0))
            else:
                a.add_patch(Rectangle((i-.461,j-.418),.922,.836,color=faint,lw=0))
                a.text(i,j,'Absent',color=slate,fontsize=6.9,ha='center',va='center')
    for sp in a.spines.values():sp.set_visible(False)
    a.tick_params(axis='both',length=0)
    label(f,.213,.873,'NR1I2',7.3,color=rust,ha='center',weight='bold')
    label(f,.625,.873,'Untreated controls',7.3,color=teal,ha='center',weight='bold')
    label(f,.009,.737,'Plate',7.2,weight='bold')
    label(f,.553,.563,'Export position',7.3,ha='center',color=slate)
    panel(f,.007,.495,'b','Sensitivity of gene lists to construct, plate and weighting')
    labels=['All profiles','Equal plate weights','Eight common positions','F08 only','F24 only','X1 only','X2.L2 only','X3.L2 only','Omit X1','Omit X2.L2','Omit X3.L2']
    tags=['original','equal_plates','eight_common_positions','construct_F08','construct_F24','only_X1','only_X2.L2','only_X3.L2','omit_X1','omit_X2.L2','omit_X3.L2']
    for ix,(method,ttl,color) in enumerate([('ratio','Ratio score',navy),('Welch','Welch statistic',teal)]):
        b=f.add_axes([.227+ix*.394,.091,.349,.329])
        base(b);b.set(ylim=(10.5,-.5),xlim=(-2,60),xticks=[0,10,20,30,40,50,60],yticks=range(11),yticklabels=labels if not ix else [])
        b.set_title(ttl,size=7.6,pad=3.5)
        for i,key in enumerate(tags):
            if i%2==0:b.axhspan(i-.47,i+.47,color='#F2F6F8',zorder=-4,lw=0)
            q,=[t for t in r if t['method']==method and t['design']==key]
            if q['shared']=='NA':
                b.text(1,i,'Undefined for '+q['undefined']+(' gene' if q['undefined']=='1' else ' genes'),size=6.8,va='center',color=slate)
                continue
            x=int(q['shared'])
            b.plot([0,x],[i,i],lw=.95,color=gray)
            b.plot([x],[i],marker='o',ms=3.96,color=color,mew=.25,mec='white')
            b.text(x+1.9,i,str(x),size=6.9,va='center',color=ink)
    label(f,.57,.014,'Shared symbols out of 200',7.5,ha='center')
    save(f,'Supplementary_Figure_3')
for fn in (fig1,fig2,fig3,fig4,scores,fig5,fig6,sup1,sup2,sup3):fn()
