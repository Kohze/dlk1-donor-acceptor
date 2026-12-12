"""Draw Figure 6 and export the liver library and stage coverage behind it."""
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
import numpy as np
import pandas as pd

root = Path(__file__).resolve().parent
def read(name):
    return pd.read_table(root / name)

enc = read("dlk1_prenatal_inventory_audit.tsv").query("tissue=='liver'").copy()
enc["series"] = "ENCODE " + enc.strain
card = read("dlk1_independent_forms.tsv").query("tissue=='liver' and phase=='embryo'").copy()
card["series"] = "Cardoso-Moreira"
sorted_liver = read("fetal_sorted_liver_population.tsv").assign(series="Sorted DLK+")
cols = ["series", "sample", "day", "C", "C2", "D", "D2"]
libs = pd.concat([frame.rename(columns=rename)[cols] for frame, rename in [
    (enc, {"biosample":"sample", "age":"day"}),
    (card, {"unit":"sample"}),
    (sorted_liver, {"geo_accession":"sample", "stage":"day"})]], ignore_index=True)
libs["C_far"] = libs.C + libs.C2
libs["D_far"] = libs.D + libs.D2
libs["passes"] = (libs.C_far >= 20) & (libs.D_far >= 20)
assert libs["sample"].is_unique and len(libs) == 74
data = read("fetal_donor_mixture_specimens.tsv").query("minimum==20").copy()
passing = libs.loc[libs.passes].set_index("sample").sort_index()
pd.testing.assert_frame_equal(passing[cols[2:]], data.set_index("sample").sort_index()[cols[2:]], check_dtype=False)
data = data.join(passing.series, on="sample")
data["gap"] = data.acceptor_D - data.acceptor_C
styles = {"ENCODE B6NCrl":"#485565", "ENCODE C57BL/6J":"#485565",
          "Cardoso-Moreira":"#A95828", "Sorted DLK+":"#167477"}
days = sorted(libs.day.unique())
grid = pd.MultiIndex.from_product([styles, days], names=["series","day"])
coverage = libs.groupby(["series","day"]).passes.agg(passing="sum", assayed="size").reindex(grid,fill_value=0)
libs.sort_values(["series","day","sample"]).to_csv(root/"figure6_library_coverage.tsv",sep="\t",index=False)
coverage.to_csv(root/"figure6_stage_coverage.tsv",sep="\t")
plt.rcParams.update({"font.size":9,"pdf.fonttype":42,"svg.fonttype":"none"})
fig = plt.figure(figsize=(7.1,4.7),layout="constrained")
gs = fig.add_gridspec(2,2,height_ratios=[2.5,1.35])
a,b,c = fig.add_subplot(gs[0,0]),fig.add_subplot(gs[0,1]),fig.add_subplot(gs[1,:])
for series,color in styles.items():
    g = data[data.series==series]
    diamonds = series == "ENCODE C57BL/6J"
    symbol = dict(marker="D",facecolors="none",edgecolors=color) if diamonds else dict(marker="o",color=color)
    a.scatter(g.day,g.gap,s=15,alpha=.85 if diamonds else .45,label=series if diamonds else None,**symbol)
    b.scatter(g.gap,g.association_term,s=17,alpha=.75,**symbol)
    if not diamonds:
        means = g.groupby("day").gap.mean().reindex(np.arange(10.5,19,1))
        a.plot(means.index,means,color=color,marker="o",ms=3,lw=.9,label=series)
# Under the mixture identity a 10% D-donor fraction gives y = 0.1 x.
guide = np.array([0,data.gap.max()])
b.plot(guide,.1*guide,ls="--",lw=.85,color=".5",zorder=0)
a.set(xlabel="Embryonic day",ylabel="D donor minus C donor (pp)",title="(a) Donor-specific contrast",
      xticks=[10.5,12.5,14.5,16.5,18,18.5],xlim=(10.15,18.85))
a.set_xticklabels(["10.5","12.5","14.5","16.5","18","18.5"],rotation=45,ha="right")
b.set(xlabel="D donor minus C donor (pp)",ylabel="Four-route minus C-donor share (pp)",title="(b) Four-route RNA share")
for ax in (a,b):
    ax.axhline(0,color=".55",lw=.6)
    ax.spines[["top","right"]].set_visible(False)
handles, labels = a.get_legend_handles_labels()
b.legend(handles,labels,frameon=False,fontsize=7,loc="upper left",handlelength=1.3)
for i,series in enumerate(styles):
    for j,day in enumerate(days):
        p,n = coverage.loc[(series,day)]
        fill = "#f2f2f2" if n==0 else ("#f5d6be" if p==0 else "#d2e7e5")
        c.add_patch(Rectangle((j-.5,i-.5),1,1,facecolor=fill,edgecolor="white"))
        c.text(j,i,f"{p}/{n}" if n else "\u2013",va="center",ha="center",fontsize=8)
c.set(xlim=(-.5,len(days)-.5),ylim=(len(styles)-.5,-.5),xticks=range(len(days)),
      xticklabels=[f"{d:g}" for d in days],yticks=range(len(styles)),yticklabels=list(styles),
      xlabel="Embryonic day",title="(c) Libraries passing the depth cutoff / libraries assayed")
c.tick_params(length=0,labelsize=8)
for spine in c.spines.values(): spine.set_visible(False)
for ext in ("svg","pdf"): fig.savefig(root/f"fetal_donor_mixture_figure.{ext}")
fig.savefig(root.parent/"developmental_mixture.pdf")
