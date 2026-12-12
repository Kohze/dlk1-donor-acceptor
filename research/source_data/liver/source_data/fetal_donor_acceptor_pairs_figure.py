"""Display donor-associated acceptor-pair use and within-cell estimates."""
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

root=Path(__file__).resolve().parent
data=pd.read_table(root/'fetal_donor_acceptor_pairs.tsv')
cells=pd.read_table(root/'fetal_donor_acceptor_pairs_cells.tsv').set_index('subset')
fine=pd.read_table(root/'fetal_sorted_liver_cell_test.tsv').iloc[0]
plt.rcParams.update({'font.size':9,'pdf.fonttype':42,'svg.fonttype':'none'})
fig,(a,b)=plt.subplots(1,2,figsize=(7.1,3.55),layout='constrained')
for j,(label,color) in enumerate([('ENCODE','#555966'),('Cardoso-Moreira','#a95828'),('sorted','#167477')]):
    g=data[data.cohort==label].sort_values('pair_difference')
    a.scatter(j+np.linspace(-.11,.11,len(g)),g.pair_difference,s=18,color=color)
    a.hlines(g.pair_difference.median(),j-.23,j+.23,color='#26282b',lw=1.5)
a.axhline(0,color='.55',lw=.8)
a.set(xticks=range(3),xticklabels=[f"{name}\n(n={sum(data.cohort==key)})" for name,key in [("ENCODE","ENCODE"),("Cardoso-\nMoreira","Cardoso-Moreira"),("Sorted DLK+","sorted")]],ylabel='Far-pair use: D minus C donor (pp)',title='(a) Fetal liver populations')
for i,(est,lo,hi) in enumerate([(cells.loc['all','odds'],cells.loc['all','lower'],cells.loc['all','upper']),
    (cells.loc['one D read','odds'],cells.loc['one D read','lower'],cells.loc['one D read','upper']),
    (fine.odds_ratio,fine.lower,fine.upper)]):
    b.plot([lo,hi],[i,i],color='#647279')
    b.scatter(est,i,s=30,color='#166e74')
b.axvline(1,color='.5',lw=.8,ls=':')
b.set(xscale='log',xlim=(.4,12),yticks=range(3),yticklabels=[f"Farther pair\n({cells.loc['all','informative']} cells)",f"One D read\n({cells.loc['one D read','informative']} cells)",f"Last acceptor\n({int(fine.informative)} cells)"],ylim=(2.65,-.65),xlabel='Within-cell odds ratio (D versus C)',title='(b) DLK-positive cells')
b.set_xticks([.5,1,2,4,8],labels=['0.5','1','2','4','8'])
for ax in (a,b):ax.spines[['top','right']].set_visible(False)
fig.savefig(root.parent/"donor_acceptor_pairs.pdf")
for ext in ('svg','pdf'):fig.savefig(root/('fetal_donor_acceptor_pairs_figure.'+ext))
