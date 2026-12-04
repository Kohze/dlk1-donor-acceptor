"""Plot the measured splice-site geometry, library decomposition and long-read counts."""
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

root=Path(__file__).resolve().parent
data=pd.read_table(root/"source_data/fetal_donor_acceptor_pairs.tsv")
reads=pd.read_table(root/"long_read_routes.tsv").query("capture=='pre'").copy()
reads["donor"]=reads.route.str[0]
reads["farther"]=~reads.route.str.contains("_")
plt.rcParams.update({"font.family":"DejaVu Sans","font.size":9,"pdf.fonttype":42,
                     "axes.spines.right":False,"axes.spines.top":False})
fig=plt.figure(figsize=(7.1,5.1),layout="constrained")
grid=fig.add_gridspec(2,2,height_ratios=[.75,1.3])
ax=fig.add_subplot(grid[0,:])
# Separate the clustered acceptors so all eight donor-acceptor routes can be seen.
from matplotlib.path import Path as PlotPath
from matplotlib.patches import PathPatch
ax.set(xlim=(0,1),ylim=(-.24,1.05))
sites=[.08,.27,.54,.64,.82,.92]
ax.hlines(0,.035,.965,color=".65",lw=.8)
for start,color,dash in [(sites[0],"#305a76","-"),(sites[1],"#a45a2c","--")]:
    for end in sites[2:]:
        height=(end-start)*1.45
        path=PlotPath([(start,0),((start+end)/2,height),(end,0)],
                      [PlotPath.MOVETO,PlotPath.CURVE3,PlotPath.CURVE3])
        ax.add_patch(PathPatch(path,fill=False,color=color,lw=1,linestyle=dash))
for x,name in zip(sites,["D donor","C donor","042","045","111","117"]):
    ax.vlines(x,-.025,.04,color=".2",lw=1)
    ax.text(x,-.06,name,ha="center",va="top",fontsize=8)
for x,name in [(.59,"Nearer pair"),(.87,"Farther pair")]:
    ax.text(x,.85,name,ha="center",fontsize=9)
ax.axis("off");ax.set_title("a   Two donors can each join four acceptors",loc="left",weight="bold")
ax=fig.add_subplot(grid[1,0])
for cohort,color in [("ENCODE","#485565"),("Cardoso-Moreira","#af642d"),("sorted","#11736a")]:
    g=data[data.cohort==cohort]
    ax.scatter(g.within_term,g.pair_term,s=17,color=color,label="Sorted DLK+" if cohort=="sorted" else cohort)
lim=[min(-2,data.within_term.min()-1),max(data.pair_term.max(),data.within_term.max())+2]
ax.plot(lim,lim,color=".6",ls=":",lw=1)
ax.set(xlim=lim,ylim=lim,aspect="equal",xlabel="Within-pair contribution (pp)",ylabel="Between-pair contribution (pp)")
ax.set_title("b   Contribution to last-acceptor use",loc="left",weight="bold",fontsize=9)
ax.legend(frameon=False,fontsize=7)
ax=fig.add_subplot(grid[1,1])
for i,(technology,donor) in enumerate([(p,d) for p in ["ont-Crg","pacBioSII-Cshl"] for d in ["C","D"]]):
    g=reads[(reads.platform==technology)&(reads.donor==donor)]
    for offset,subset,color in [(-.12,g,"#77718b"),(.12,g[g.sequence_confirmed],"#207b70")]:
        n=len(subset); k=int(subset.farther.sum())
        ax.scatter(i+offset,100*k/n,color=color,s=23)
        ax.text(i+offset,100*k/n+(3 if offset>0 else -6),f"{k}/{n}",ha="center",fontsize=7,rotation=12)
ax.set(xlim=(-.48,3.55),xticks=range(4),xticklabels=["ONT C","ONT D","PacBio C","PacBio D"],yticks=[50,60,70,80,90,100],ylim=(45,110),
       ylabel="Reads joining farther pair (%)")
ax.tick_params(axis="x",labelsize=8);ax.set_title("c   Embryonic liver long reads",loc="left",weight="bold",fontsize=9)
for label,color in [("Exact gap","#77718b"),("Gap + sequence","#207b70")]:
    ax.scatter([],[],s=18,color=color,label=label)
ax.legend(frameon=False,fontsize=7,loc="lower center")
fig.savefig(root/"acceptor_evidence.pdf")
