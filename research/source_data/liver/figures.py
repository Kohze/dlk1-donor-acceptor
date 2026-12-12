"""Main figures. All dimensions below are in print points at 158 mm width."""
from pathlib import Path
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle
from matplotlib import ticker
import pandas as pd
import numpy as np
from itertools import combinations
root=Path(__file__).resolve().parent
src=root/'source_data'
out=root/'figures'
out.mkdir(exist_ok=True)
data=out/'values'
data.mkdir(exist_ok=True)
def rd(n):return pd.read_table(src/(n+'.tsv'))
def write(a,n):
    a.to_csv(data/(n+'.tsv'),sep='\t',float_format='%.12g',index=False,lineterminator='\n')
ink='#142c40';grey='#526677';line='#a2b3c0';grid='#d9e3e9'
teal='#00786d';blue='#285a9f';rust='#b84b1e';plum='#764c91';sea='#e5f4f1'
mpl.rcParams.update({'font.family':'sans-serif','font.sans-serif':['Arial','DejaVu Sans'],'font.size':8,
    'text.color':ink,'axes.labelcolor':ink,'xtick.color':ink,'ytick.color':ink,
    'axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':grey,
    'axes.linewidth':.55,'xtick.major.size':2.5,'ytick.major.size':2.5,
    'xtick.major.width':.6,'ytick.major.width':.6,'xtick.major.pad':3,'ytick.major.pad':3,
    'pdf.fonttype':42,'svg.fonttype':'none','svg.hashsalt':'dlk1-final','axes.unicode_minus':True,
    'savefig.facecolor':'white','mathtext.fontset':'dejavusans','lines.solid_capstyle':'round'})
W=158*72/25.4
def start(height):
    global f,H,checked
    H=height
    f=plt.figure(figsize=(W/72,H/72),dpi=144)
    checked=[]
def label(x,y,t,col=ink,size=8,ha='left',bold=False,**kw):
    return f.text(x/W,1-y/H,t,va='center',ha=ha,fontsize=size,color=col,weight='bold' if bold else 'normal',**kw)
def panel(letter,x,y,t):
    label(x,y-.8,letter,size=11.4,bold=True)
    label(x+14,y,t,size=9.4,bold=True)
def key(x,y,text,col,m='o',ls='-',fill=True):
    f.add_artist(Line2D([x/W,(x+6)/W,(x+12)/W],[1-y/H]*3,marker=m,markevery=[1],ms=4.2,
                        lw=1.1,color=col,ls=ls,mfc=col if fill else 'white',mew=.9,transform=f.transFigure))
    label(x+16,y,text,size=7.8,col=col)
def axes(x,y,w,h,gr='y'):
    a=f.add_axes([x/W,1-(y+h)/H,w/W,h/H])
    a.set_axisbelow(True)
    if gr:a.grid(axis=gr,color=grid,lw=.5)
    return a
def canvas(x,y,w,h,x0=0,x1=None):
    a=axes(x,y,w,h,None);a.set(xlim=(x0,w if x1 is None else x1),ylim=(h,0));a.axis('off');return a
def dot(a,x,y,c,m='o',size=4,solid=True,ident=None,layer=5):
    assert np.isfinite(x) and np.isfinite(y)
    z=a.plot(x,y,marker=m,ls='none',mec=c,mfc=c if solid else 'white',ms=size,mew=.85,zorder=layer)[0]
    if ident:
        z.set_gid('point-'+ident)
        checked.append((a,x,y,size,ident))
def save(i):
    f.canvas.draw()
    ids=set()
    for a,x,y,sz,uid in checked:
        assert uid not in ids,uid
        ids.add(uid)
        for t,lims,length in [(x,a.get_xlim(),a.bbox.width),(y,a.get_ylim(),a.bbox.height)]:
            assert min(lims)<=t<=max(lims),uid
        xp,yp=a.transData.transform((x,y))
        r=sz*f.dpi/144
        assert a.bbox.contains(xp-r,yp-r) and a.bbox.contains(xp+r,yp+r),('clipped',uid)
    for o in f.findobj(mpl.text.Text):
        if not o.get_visible() or not o.get_text():continue
        b=o.get_window_extent()
        assert b.x0>=-1 and b.y0>=-1 and b.x1<=f.bbox.x1+1 and b.y1<=f.bbox.y1+1,(i,o,b)
    for ext in ['pdf','svg','png']:
        meta={'Creator':'Robin Gounder and Samuel Schmidt'}
        if ext=='pdf':meta.update(CreationDate=None,ModDate=None)
        if ext=='svg':meta.update(Date=None)
        f.savefig(out/f'figure{i}.{ext}',dpi=600,metadata=meta)
    plt.close(f)
    print('Figure',i,len(ids),'individually keyed observations checked')
import sys,runpy,re
from unittest.mock import patch
from matplotlib.figure import Figure
sys.path.insert(0,str(src))
want=lambda i:len(sys.argv)==1 or str(i) in sys.argv
def collect(fn,i):
    found=[]
    to_csv=pd.DataFrame.to_csv
    def redirect(df,filename,*a,**k):
        return to_csv(df,data/Path(filename).name,*a,**k)
    with patch.object(Figure,'savefig',lambda fig,*a,**k:found.append(fig)),patch.object(pd.DataFrame,'to_csv',redirect),patch.object(plt,'close',lambda *a:None):
        fn()
    if i in ('E1','E4'):
        assert len(set(found))==2
        k=0 if i=='E1' else -1
        plt.close(found[-1-k])
        return found[k]
    assert len(set(found))==1
    return found[0]
cohorts=[('ENCODE','ENCODE',blue,'o'),('Cardoso-Moreira','Cardoso-Moreira',rust,'s'),('sorted','Sorted DLK+',teal,'^')]
q=rd('fetal_donor_acceptor_pairs')
assert len(q)==48 and (q.pair_term>q.within_term).sum()==47
assert np.allclose(q.within_term+q.pair_term,q.total_gap)
assert np.allclose(q.pair_difference,100*((q.D+q.D2)/(q.D+q.D2+q.D_042+q.D_045)-(q.C+q.C2)/(q.C+q.C2+q.C_042+q.C_045)))
write(q,'1b_2a_donors')
def routes():
    start(340)
    panel('a',1,7,'Four acceptors downstream of two splice donors')
    a=canvas(1,21,445,104)
    X=[20,91,224,266,371,413]
    for xc,title,c in [(245,'Nearer pair',plum),(392,'Farther pair',teal)]:
        a.add_patch(Rectangle((xc-41,9),82,86,fc=c,ec='none',alpha=.075))
        a.text(xc,4,title,ha='center',color=c,weight='bold')
    u=np.linspace(0,1,160)
    a.plot([2,441],[77,77],color=line,lw=2)
    for j,end in enumerate(X[2:]):
        c=plum if j<2 else teal
        for k,x in enumerate(X[:2]):
            a.plot(x+(end-x)*u,77-(32+10*j-15*k)*4*u*(1-u),color=c,ls='--' if k else '-',lw=1.35)
    for j,(x,lab) in enumerate(zip(X,['D donor','C donor','042','045','111','117'])):
        a.plot([x,x],[74,80],color=ink,lw=2)
        a.text(x,89,lab,ha='center',weight='bold')
    panel('b',1,134,'Components of the donor contrast')
    panel('c',225,134,'Pre-capture liver reads')
    for x,(_,lab,c,mk) in zip([2,57,148],cohorts):key(x,151,lab,c,mk,'')
    key(247,151,'Gap',grey,'o','',False);key(309,151,'Gap and sequence',teal,'s','')
    a=axes(37,165,169,141)
    a.set(xlim=(-2.8,16.9),ylim=(-2,48),xticks=[0,5,10,15],yticks=[0,10,20,30,40],xlabel='Within-pair contribution (pp)',ylabel='Between-pair contribution (pp)')
    a.plot([-2,17],[-2,17],ls=':',lw=1,color=grey)
    for cohort,_,c,mk in cohorts:
        for r in q[q.cohort==cohort].itertuples():dot(a,r.within_term,r.pair_term,c,mk,3.8,False,r.sample)
    a.text(15.8,44,'47/48 above equality',ha='right',weight='bold',size=7.6)
    a=axes(261,165,182,141)
    a.set(xlim=(-.55,3.55),ylim=(61,108),xticks=range(4),xticklabels=['ONT C','ONT D','PacBio C','PacBio D'],yticks=[70,80,90,100],ylabel='Joining farther pair (%)',xlabel='Platform and donor')
    a.axvspan(1.5,3.55,fc=sea,alpha=.52)
    r=pd.read_table(root/'long_read_routes.tsv').query("capture=='pre'").copy()
    r['donor']=r.route.str[0];r['farther']=~r.route.str.contains('_')
    rows=[]
    for j,(tech,d) in enumerate([(tech,d) for tech in ['ont-Crg','pacBioSII-Cshl'] for d in 'CD']):
        sub=r[(r.platform==tech)&(r.donor==d)]
        yy=[]
        for k,t in enumerate([sub,sub[sub.sequence_confirmed]]):
            n=len(t);y=int(t.farther.sum());v=100*y/n;xx=j+(.12 if k else -.12)
            rows.append([tech,d,['gap','gap and sequence'][k],y,n,v])
            yy.append(v);c=teal if k else grey
            dot(a,xx,v,c,'s' if k else 'o',4.4,k,f'{tech}{d}{k}')
            a.text(j,v+(4.2 if k else -4.7),f'{y}/{n}',ha='center',va='center',color=c,size=7.6,weight='bold' if k else 'normal')
        a.plot([j-.12,j+.12],yy,c=line,lw=.9)
    write(pd.DataFrame(rows,columns=['platform','donor','filter','farther','total','percent']),'1c_molecules')
    save(1)
def forest():
    from verify_expanded_gates import conditional
    start(381)
    panel('a',1,7,'Farther-pair preference across 48 liver libraries')
    a=axes(43,26,396,113)
    a.set(xlim=(-.5,2.5),ylim=(-3,51),yticks=[0,10,20,30,40,50],xticks=range(3),xticklabels=[f'{t}  (n = {sum(q.cohort==g)})' for g,t,_,_ in cohorts],ylabel='D minus C (pp)')
    a.axhline(0,color=grey,lw=.75,ls=':')
    for j,(group,lab,col,mk) in enumerate(cohorts):
        sub=q[q.cohort==group].sort_values('pair_difference')
        y=sub.pair_difference.median()
        for x,r in zip(j+np.linspace(-.31,.16,len(sub)),sub.itertuples()):dot(a,x,r.pair_difference,col,mk,4,True,r.sample)
        a.plot([j-.34,j+.19],[y,y],color=ink,lw=1.3,zorder=6)
        a.text(j+.23,y,f'{y:.1f}',va='center',weight='bold')
    panel('b',1,176,'Donor contrasts within untreated cells')
    cells=pd.read_table(src/'fetal_sorted_liver_counts.tsv',keep_default_na=False)
    cells=cells[(cells.platform=='GPL17021')&cells.treatment.str.casefold().eq('na')&cells['culture time'].str.casefold().eq('na')]
    gates=['P1 gate, DLK+','P2 gate, EpCAM+']
    cells=cells[cells.sorting.isin(gates)]
    assert len(cells)==447 and cells.geo_accession.is_unique
    rows=[]
    for k in range(2):
        for j,g in enumerate(gates+['Both gates']):
            s=cells if j==2 else cells[cells.sorting==g]
            counts=s[['D2','D','C2','C']].to_numpy() if k else np.column_stack((s.D+s.D2,s.D_042+s.D_045,s.C+s.C2,s.C_042+s.C_045))
            rows.append((k,['DLK+','EpCAM+','Both gates'][j],*conditional(counts)))
        if not k:rows.append((0,'DLK+, one D read',*rd('fetal_donor_acceptor_pairs_cells').set_index('subset').loc['one D read',['informative','odds','lower','upper']]))
    assert [int(r[2]) for r in rows]==[65,45,110,51,48,29,77]
    write(pd.DataFrame(rows,columns=['within_farther','group','cells','odds_ratio','lower','upper']),'2b_cell_intervals')
    label(5,195,'Sorting group',grey,bold=True);label(121,195,'Cells',grey,ha='right',bold=True);label(325,195,'Odds ratio  (95% CI)',grey,bold=True)
    label(5,211,'Farther vs nearer pair',teal,bold=True);label(5,287,'Last vs penultimate',plum,bold=True)
    a=axes(139,204,173,149,'x');a.set_xscale('log')
    a.set(xlim=(.25,16),ylim=(149,0),xticks=[.25,.5,1,2,4,8,16],xticklabels=['0.25','0.5','1','2','4','8','16'])
    a.xaxis.set_minor_locator(ticker.NullLocator());a.spines['left'].set_visible(False);a.set_yticks([])
    a.axvline(1,lw=1.15,c=ink,ls=':')
    for j,((k,group,n,o,l,h),y) in enumerate(zip(rows,[226,241,256,271,303,319,335])):
        bold=group=='Both gates';col=plum if k else teal
        label(8,y,group,bold=bold);label(120,y,str(int(n)),ha='right',bold=bold)
        label(325,y,f'{o:.2f}  ({l:.2f}–{h:.2f})',col=col,bold=bold)
        assert .25<l<o<h<16
        a.errorbar(o,y-204,xerr=[[o-l],[h-o]],fmt='none',color=col,lw=1.5 if bold else 1,capsize=2)
        dot(a,o,y-204,col,'D' if bold else 'o',5 if bold else 4,j!=3,'or'+str(j))
    label(225,376,'D versus C odds ratio',ha='center')
    save(2)
if want(1):routes()
if want(2):forest()
def script(path):return lambda:runpy.run_path(str(path),run_name='__main__')
jobs={3:script(root/'cell_randomization.py'),4:script(root/'atlas_contrasts.py'),5:script(src/'fetal_embryo_geometry_figure.py'),6:script(src/'fetal_donor_mixture_figure.py')}

def native(i,fn):
    global f
    f=collect(fn,i)
    lead='reporter' in globals()
    aa=f.axes
    if lead:
        sizes={2:(6.85,6.85),3:(6.8,5.7),4:(6.93,6.93),5:(7,6.75),6:(7.05,7),7:(7.5,3.35),8:(7.5,5.5),'E1':(6.7,2.75),'E2':(6.7,2.7),'E3':(6.7,2.75),'E4':(6.55,3.05),'E5':(7.1,5.9)}
        if i==2:
            aa[3].set_xlim(-.48,1.48)
            for item in aa[3].collections:
                if isinstance(item,mpl.collections.PathCollection):item.set_sizes([10])
        if i==4:
            aa[2].set_ylim(top=2.6)
            aa[2].legend(frameon=False,ncol=3,loc='upper left',columnspacing=.9,fontsize=7.4)
        if i==5:
            aa[5].legend(frameon=False,loc='center right',fontsize=7.6)
            aa[2].set(xlim=(-2,102),ylim=(-3,104))
        if i==6:
            aa[1].set_ylim(7.7,-1.28)
            a=aa[0]
            a.set(xlim=(350,805),ylim=(-.24,2.88),xticks=[400,500,600,700,800])
            for obj in list(a.collections):
                seg=obj.get_segments()
                if len(seg)==1 and seg[0][0,1]==seg[0][1,1]:
                    y=seg[0][0,1];obj.set_segments([[(350,y),(805,y)]])
                else:
                    xx=[s[0,0] for s in seg]
                    a.scatter(xx,[seg[0][0,1]-.085]*len(xx),marker='|',s=9,linewidths=.65,color=obj.get_colors()[0])
            aa[1].set_title('b   Later-window reads by specimen',loc='left')
        if i==7:
            for a in aa[1:]:a.set_xlim(-.35,2.35)
        if i==8:
            for a in aa[3:]:a.margins(x=.09,y=.09)
        if i in ('E1','E3'):
            titles=['Library retention','C2 estimates'] if i=='E1' else ['Gene abundance','Junction usage']
            for j,a in enumerate(aa):
                for t in list(a.texts):t.remove()
                a.set_title('ab'[j]+'   '+titles[j],loc='left')
                if i=='E1':a.set_xticks([10,20,50,100])
        if i=='E4':
            aa[0].set_ylim(42,102)
            aa[0].set_title('Lower 95% Wilson bounds across 110 specimens',loc='left')
    else:
        sizes={3:(6.95,4.96),4:(6.9,3.6),5:(7.3,5.9),6:(7.1,4.95)}
        if i==4:
            aa[0].set_ylim(66,101)
            # Separate the two markers at E18.5 without altering either day or percentage.
            aa[0].lines[1].set_markerfacecolor('none')
            aa[0].lines[1].set_markersize(6)
            aa[0].lines[0].set_markersize(3.6)
            for a in aa:a.margins(x=.07)
        if i==6:
            aa[0].set_xticks([10.5,12.5,14.5,16.5,18.5])
            aa[0].tick_params(axis='x',rotation=0)
    f.set_size_inches(*sizes[i])
    f.set_layout_engine('constrained',w_pad=.055,h_pad=.073,wspace=.048,hspace=.055,rect=(0,.226,1,.774) if lead and i==4 else (0,0,1,1))
    for j,a in enumerate(aa):
        a.set_axisbelow(True)
        a.spines[['top','right']].set_visible(False)
        for sp in a.spines.values():sp.set(color=line,linewidth=.7)
        if a.axison and not ((lead and (i,j) in [(2,0),(5,4),(6,0)]) or (not lead and (i,j) in [(5,2),(6,2)])):
            direction='x' if (lead and (i,j) in [(2,2),(2,4),(2,5),(3,0),(4,1),(5,0),(5,1),(6,1),(6,2)]) or (not lead and (i,j)==(5,3)) else 'y'
            a.grid(axis=direction,linewidth=.45,color=grid)
        t=a.get_title(loc='left') or a.get_title()
        t=re.sub(r'^\(?([a-f])\)?\s+',r'\1   ',t)
        if t:
            a.set_title('')
            a.set_title(t,loc='left',size=9.45 if len(t)<30 else 9.05,color=ink,weight='bold',pad=18 if not lead and i==3 else 7)
        if not lead and i==3:
            for bar in a.patches:bar.set_facecolor('#8ebebd')
        for t in a.get_xticklabels()+a.get_yticklabels():t.set_fontsize(8)
        for t in [a.xaxis.label,a.yaxis.label]:t.set_size(8.65)
    for t in f.findobj(mpl.text.Text):
        t.set_fontfamily(['Arial','DejaVu Sans'])
        t.set_fontsize(max(7.5,t.get_fontsize()))
        if t.get_color() in ('k','black','#000000'):t.set_color(ink)
    if lead and i==4:reporter()
    f.canvas.draw()
    rows=[]
    for j,a in enumerate(f.axes):
        series=0
        def add(kind,xy):
            nonlocal series
            series+=1
            for k,(x,y) in enumerate(xy):
                if not np.isfinite(x+y):continue
                xx,yy=a.transData.transform((x,y))
                ok=a.bbox.padded(.05).contains(xx,yy)
                rows.append([chr(97+j),kind,series,k,x,y,ok])
        for obj in a.lines:
            if obj.get_transform()==a.transData:add('line',obj.get_xydata())
        for obj in a.collections:
            if isinstance(obj,mpl.collections.PathCollection):add('marker',obj.get_offsets())
            if isinstance(obj,mpl.collections.LineCollection):
                for xy in obj.get_segments():add('segment',xy)
        for obj in a.patches:
            if isinstance(obj,Rectangle) and obj.get_data_transform()==a.transData:add('bar',[(obj.get_x()+obj.get_width()/2,obj.get_y()+obj.get_height())])
            if hasattr(obj,'get_data') and type(obj).__name__=='StepPatch':
                ds=obj.get_data();add('step',list(zip(ds.edges,ds.values)))
    tab=pd.DataFrame(rows,columns=['panel','type','series','index','x','y','inside'])
    write(tab,str(i)+'_coordinates')
    miss=tab.loc[~tab.inside]
    assert not len(miss),(i,'OUTSIDE',len(miss),miss.head(5).to_string(index=False))
    for ext in ['pdf','svg','png']:
        kw={'Creator':'Robin Gounder and Samuel Schmidt'}
        if ext=='pdf':kw.update(CreationDate=None,ModDate=None)
        if ext=='svg':kw.update(Date=None)
        f.savefig(out/f'figure{i}.{ext}',dpi=600,metadata=kw,bbox_inches='tight',pad_inches=.05)
    print(i,len(tab),'coordinates')
    plt.close(f)
for i,fn in jobs.items():
    if want(i):
        with mpl.rc_context():native(i,fn)

