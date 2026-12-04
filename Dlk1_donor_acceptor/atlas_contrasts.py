"""Reproduce the external cohort table and the developmental validation figure."""
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from statsmodels.stats.proportion import confint_proportions_2indep

root=Path(__file__).resolve().parent
d=pd.read_table(root/"independent_atlas_junctions.tsv")
d["stage"]=d.experiment_title.str.extract(r"development-(E[\d.]+)\.fq")
d["day"]=d.stage.str[1:].astype(float)
d=d.sort_values("day").reset_index(drop=True)
cf=d.C+d.C2
df=d.D+d.D2
ct=cf+d.C_042+d.C_045
dt=df+d.D_042+d.D_045
assert len(d)==7 and min(ct.min(),dt.min())>=20
d["delta"]=100*(df/dt-cf/ct)
d["fine"]=100*(d.D2/df-d.C2/cf)
d["between_term"]=50*(df/dt-cf/ct)*(d.D2/df+d.C2/cf)
d["fine_term"]=50*(df/dt+cf/ct)*(d.D2/df-d.C2/cf)
assert np.allclose(d.between_term+d.fine_term,100*(d.D2/dt-d.C2/ct))
for i in d.index:
    for lhs,lt,rhs,rt,prefix in [(df,dt,cf,ct,""),(d.D2,df,d.C2,cf,"fine_")]:
        interval=confint_proportions_2indep(int(lhs[i]),int(lt[i]),int(rhs[i]),int(rt[i]),method="newcomb")
        d.loc[i,[prefix+"lo",prefix+"hi"]]=100*np.array(interval)
d.to_csv(root/"atlas_contrasts.tsv",sep="\t",index=False)
plt.rcParams.update({"font.family":"DejaVu Sans","font.size":9,"pdf.fonttype":42,
                     "axes.spines.right":False,"axes.spines.top":False})
fig,(a,b)=plt.subplots(1,2,figsize=(7.1,3.35),layout="constrained")
for group,n,total,color in [("D donor",df,dt,"#0c7067"),("C donor",cf,ct,"#a45a2c")]:
    a.plot(d.day,100*n/total,"o-" if group=="D donor" else "s--",lw=1,ms=4,color=color,label=group)
a.set(ylabel="Reads joining farther pair (%)",ylim=(65,102))
a.legend(frameon=False,loc="lower right",fontsize=8)
for label,key,prefix,offset,color in [("Between pairs","delta","",-.12,"#0c7067"),
                                      ("Within farther pair","fine","fine_",.12,"#67568b")]:
    b.errorbar(d.day+offset,d[key],yerr=[d[key]-d[prefix+"lo"],d[prefix+"hi"]-d[key]],
               fmt="o" if key=="delta" else "s",ms=3,color=color,lw=1,capsize=2,label=label)
b.axhline(0,color=".6",ls=":",lw=1);b.set_ylabel("D minus C (percentage points)")
b.legend(frameon=False,fontsize=7,loc="lower left")
for ax,t in [(a,"a   Acceptor-pair usage"),(b,"b   Conditional donor contrasts")]:
    ax.set_title(t,loc="left",weight="bold")
    ax.set(xticks=d.day,xlabel="Embryonic day")
fig.savefig(root/"independent_atlas.pdf")
