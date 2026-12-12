"""Main figures. All dimensions below are in print points at 158 mm width."""
from init import *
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
src=r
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
 f.savefig(out/(n+'.png'),dpi=180)
 plt.close(f)
def block(x,y,w,h,c):
 f.add_artist(Rectangle((x/W,1-(y+h)/H),w/W,h/H,color=c,lw=0,transform=f.transFigure,zorder=-2))

def segment(x,y,x1,y1,color,th=1):
 f.add_artist(Line2D([x/W,x1/W],[1-y/H,1-y1/H],color=color,lw=th,transform=f.transFigure))
def pt(x,y,c,ms=4,m='o'):
 f.add_artist(Line2D([x/W],[1-y/H],marker=m,ms=ms,color=c,mew=0,transform=f.transFigure))
def band(y):segment(2,y,445,y,grid,.7)
start(334)
panel('a',2,11,'Conditional differences and their contributions to the pooled fraction')
t=rd('contribution_project').sort_values('median')
ax=axes(41,40,393,107)
for i,q in enumerate(t.itertuples()):
 d1=rd('contribution_runs');diff=d1[d1.project==q.project].pair.median()
 co=blue if q.panel=='original' else teal
 ax.plot([i,i],[q.median,diff],color=line,lw=.8);ax.plot(i,diff,'o',ms=4,mfc='white',mec=co,mew=.85);ax.plot(i,q.median,'o',color=co,ms=4)
ax.set(xlim=(-1,39),ylim=(-2,36),xticks=[0,9,19,29,38],xticklabels=[1,10,20,30,39],ylabel='Difference (points)',xlabel='Project rank by median contribution')
key(43,26,'Donor difference',grey,ls='none',fill=False);key(151,26,'Contribution',grey,ls='none');key(270,26,'Original',blue);key(354,26,'Additional',teal)
band(186)
panel('b',2,201,'Far acceptor pair by donor')
panel('c',231,201,'Maternal share in hybrid cultures')
q=rd('cross_limits').query('rep=="all"')
for j in range(2):
 ax=axes([58,285][j],234,147,73,'x')
 for i,u in enumerate(q.itertuples()):
  a1,b1=(u.Cf/u.Cn,u.Df/u.Dn) if not j else (u.base_fraction,u.min_parental_share)
  ax.plot([100*a1,100*b1],[3-i]*2,color=line,lw=1.4)
  ax.plot(a1*100,3-i,'o',color=blue,ms=4.8);ax.plot(b1*100,3-i,'D',color=rust,ms=4)
 ax.set_yticks(range(4),['JB6 d21','JB6 d12','BJ1 d21','BJ1 d12']);ax.set_xlim((48,104) if not j else (0,36));ax.set_ylim(-.6,3.6)
 ax.xaxis.set_major_formatter(ticker.PercentFormatter(decimals=0))
key(47,218,'C donor',blue,ls='none');key(120,218,'D donor',rust,'D','none')
key(238,218,'Gene SNP bases',blue,ls='none');key(331,218,'Minimum in model',rust,'D','none')
finish('pool')
