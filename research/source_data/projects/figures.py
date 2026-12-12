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
def finish(n):
 f.savefig(out/(n+'.pdf'),metadata=dict(Creator='Matplotlib',Author='Robin Gounder and Samuel Schmidt'))
 f.savefig(out/(n+'.png'),dpi=360)
 plt.close(f)
def block(x,y,w,h,c):
 f.add_artist(Rectangle((x/W,1-(y+h)/H),w/W,h/H,color=c,lw=0,transform=f.transFigure,zorder=-2))
z=rd('projects');q=rd('annotated')
u=q[(q.eligible>=10)&q.project.isin(z.project)]
g=rd('distal10').set_index('project')
assert set(g.index)==set(z.project)
start(532)
panel('a',1,9,'The same donor comparison at two resolutions')
a=canvas(0,21,W,67)
from matplotlib.path import Path
from matplotlib.patches import PathPatch
for i,k in enumerate(['D','C']):
 for j,t in enumerate([210,244,361,395]):
  x=21+68*i;y=40
  arc=Path([(x,y),(x,y-27+10*i),(t,y-27+10*i),(t,y)],[1,4,4,4])
  a.add_patch(PathPatch(arc,lw=1,ec=[teal,plum][i],fc='none',alpha=.9))
 a.plot([x,x],[40,45],color=[teal,plum][i],lw=3)
 a.text(x,56,k,ha='center',color=[teal,plum][i],weight='bold')
for x,k in zip([210,244,361,395],['042','045','111','117']):
 a.plot([x,x],[40,45],color=ink,lw=2);a.text(x,56,k,ha='center')
for x,k in zip([53,227,378],['Donors','Proximal pair','Distal pair']):
 a.text(x,5,k,ha='center',va='center',weight='bold')
panel('b',1,104,'Distal pair among all four acceptors')
panel('c',251,104,'117 among distal reads')
for i,(l,w) in enumerate([(81,153),(276,155)]):
 a=axes(l,127,w,369,'x');a.set(xlim=(-28,56),ylim=(28.65,-.65),yticks=[],xticks=[-20,0,20,40])
 a.spines['left'].set_visible(False);a.axvline(0,c=grey,lw=.75)
 for j,r in z.iterrows():
  if j%2==0:a.axhspan(j-.5,j+.5,fc='#f2f6f8',zorder=-2)
  h=u[u.project==r.project]
  if i==1:h=h[(h.Df>=10)&(h.Cf>=10)]
  vals=(h.delta if not i else 100*(h.D2/h.Df-h.C2/h.Cf)).to_numpy()
  md=np.median(vals);assert len(vals)==(r['size'] if not i else g.loc[r.project,'size']) and np.isclose(md,r['median'] if not i else g.loc[r.project,'median'])
  if not i:
   a.text(-.53,j,r.project,transform=a.get_yaxis_transform(),fontsize=7.6,va='center')
  a.text(-.035,j,str(len(vals)),ha='right',transform=a.get_yaxis_transform(),fontsize=7.5,color=grey,va='center')
  a.plot([vals.min(),vals.max()],[j]*2,color=line,lw=.65)
  a.scatter(vals,j+np.linspace(-.19,.19,len(vals)),s=7,c=np.where(vals<0,rust,'#8fa6b6'),edgecolors='none',zorder=3)
  a.scatter(md,j,marker='D',s=20,facecolor=[teal,plum][i] if md>=0 else rust,edgecolor='white',linewidth=.45,zorder=4)
  assert vals.max()<=55 and vals.min()>=a.get_xlim()[0],(r.project,vals)
 a.set_xlabel('D minus C (percentage points)')
 label(l-5,118,'n',grey,ha='right')
label(1,118,'Project',grey)
label(6,525,'Each dot is a run. Diamonds mark project medians. Orange indicates a negative difference.',grey)
finish('panel')
start(343)
panel('a',1,9,'Sensitivity to read depth')
panel('b',237,9,'Runs below zero in the primary panel')
z1=rd('summary').iloc[:5]
a=axes(30,34,168,122)
for i,r in z1.iterrows():
 h=q[q.eligible>=int(r.analysis)].groupby('project').delta.agg(['size','median'])
 t=h[h['size']>=3]['median'].sort_values()
 assert len(t)==r.projects and np.isclose(t.median(),r.med)
 a.scatter(i+np.sin(np.arange(len(t))*2.4)*.17,t,s=7,color='#96aebe',lw=0)
 a.plot([i-.25,i+.25],[r.med]*2,c=teal,lw=2.2)
 label(47+i*33.6,26,str(len(t)),teal,ha='center',bold=True)
a.set(xticks=range(5),xticklabels=z1.analysis,xlim=(-.5,4.5),ylim=(0,48),ylabel='Project median (points)',xlabel='Minimum reads per donor')
t=rd('exceptions').sort_values('delta')
for j,(x,k) in enumerate(zip([239,336,380,434],['Run','D reads','C reads','D − C'])):label(x,34,k,grey,ha='right' if j else 'left')
for i,(_,r) in enumerate(t.iterrows()):
 y=54+18*i
 if i%2==0:block(236,y-8,207,16,'#f1f5f7')
 for j,(x,k) in enumerate(zip([239,336,380,434],[r.external_id,str(r.Dn),str(r.Cn),f'{r.delta:.2f}'.replace('-','−')])):label(x,y,k,rust if j==3 else ink,ha='right' if j else 'left')
panel('c',1,208,'Direct sequence matches in archived read prefixes')
for j,(x,k) in enumerate(zip([5,125,190,258,335,436],['Study','Flank','D distal','C distal','Odds ratio','95% interval'])):label(x,230,k,grey,ha='right' if j else 'left')
for j,r in rd('direct_summary').iterrows():
 y=250+20*j
 if j%2==0:block(1,y-9,442,18,sea)
 for i,(x,k) in enumerate(zip([5,125,190,258,335,436],['GSE174132' if j<2 else 'GSE297349',str(r.anchor)+' nt',f'{r.Df}/{r.Df+r.Dp}',f'{r.Cf}/{r.Cf+r.Cp}',f'{r.odds:.2f}' if j<2 else '∞',f'{r.low:.2f}–'+(f'{r.high:.2f}' if j<2 else '∞')])):label(x,y,k,ha='right' if i else 'left')
label(4,335,'Odds ratios condition on run margins. Both flank settings use the same underlying read pools.',grey)
finish('checks')


start(418)
panel('a',1,10,'From indexed studies to qualifying projects')
z=rd('replication')
w=rd('panel_projects');q=rd('panel_runs')
for i,(k,title,col) in enumerate([('original','Title-selected',teal),('additional','Second panel',blue)]):
 y=50+22*i
 rec=z[(z.panel==k)&(z.group=='all')&(z.endpoint=='pair')&(z.depth==10)].iloc[0]
 counts=[len(rd(('' if not i else 'validation_')+'selection')),rec.projects_passing,rec.projects,rec.positive_projects]
 label(4,y,title,col,bold=True)
 for j,(num,head) in enumerate(zip(counts,['Retrieved','≥1 eligible run','≥3 eligible runs','Positive median'])):
  x=138+j*86
  if i==0:label(x,30,head,grey,ha='center')
  block(x-37,y-9,74,18,sea if i==0 else '#e9eff8')
  label(x,y,str(num),col,ha='center',bold=True,size=9.4)
  if j<3:label(x+43,y,'→',grey,ha='center')
panel('b',1,103,'Project medians at the ten-read cutoff')
hi=max(40,np.ceil((w['median'].max()+1)/10)*10)
lo=min(-10,np.floor((w['median'].min()-1)/10)*10)
a=axes(98,125,295,113,'x')
a.set(xlim=(lo,hi),ylim=(3.55,-.55),yticks=[],xlabel='D minus C (percentage points)')
a.axvline(0,c=grey,lw=.8);a.spines['left'].set_visible(False)
for j,(endpoint,tit) in enumerate([('pair','Distal pair'),('fine','117 within pair')]):
 for i,(k,txt,col) in enumerate([('original','Title-selected',teal),('additional','Second panel',blue)]):
  row=j*2+i
  g=w[(w.endpoint==endpoint)&(w.panel==k)].sort_values('median')
  vals=g['median'].to_numpy()
  h=q[(q.endpoint==endpoint)&(q.panel==k)].groupby('project')[endpoint].median().sort_values().values
  assert np.allclose(vals,h)
  y=125+(row+.55)/4.1*113
  label(1,y-5,tit,ink,bold=True);label(1,y+5,txt,col)
  a.plot([np.quantile(vals,.25),np.quantile(vals,.75)],[row+.28]*2,color=col,lw=2)
  a.scatter(vals,row-.1+np.sin(np.arange(len(vals))*2.35)*.17,s=11,c=np.where(vals<=0,rust,col),alpha=.78,edgecolors='white',linewidths=.35,zorder=3)
  a.plot(np.median(vals),row+.28,marker='D',ms=4.4,ls='none',mfc=ink,mec='white',mew=.45,zorder=4)
  label(437,y,str(len(g)),col,ha='right',bold=True)
label(439,116,'Projects',grey,ha='right')
a.axhline(1.5,color=grid,lw=.7)
panel('c',1,285,'Median across projects')
panel('d',229,285,'Adverse reassignment in the first panel')
for j,(x,kind) in enumerate([(41,'depth'),(262,'moves')]):
 a=axes(x,310,160,76)
 if j==0:
  for i,(k,col) in enumerate([('original',teal),('additional',blue)]):
   t=z[(z.group=='all')&(z.panel==k)&(z.endpoint=='pair')].sort_values('depth')
   a.plot(range(3),t.med,c=col,marker=['o','s'][i],ms=4,lw=1.3,ls=['-','--'][i])
  a.set(xticks=range(3),xticklabels=['5','10','20'],xlabel='Minimum reads per donor',ylabel='D − C (points)')
  key(41,299,'Title-selected',teal);key(134,299,'Second',blue,'s','--')
 else:
  zc=rd('stress')
  for i,(k,col) in enumerate([('pair',teal),('fine',plum)]):
   t=zc[(zc.stress=='moves')&(zc.endpoint==k)]
   a.plot(t.amount,t['median'],color=col,marker=['o','s'][i],ms=4,lw=1.3,ls=['-','--'][i])
  a.axhline(0,lw=.75,color=grey)
  a.set(xticks=range(4),xlabel='D reads moved per run',ylabel='D − C (points)')
  key(262,299,'Distal pair',teal);key(339,299,'117 within pair',plum,'s','--')
finish('transfer')

