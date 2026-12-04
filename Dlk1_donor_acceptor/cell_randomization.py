"""Conditional randomization of donor labels with coverage selection repeated in each draw."""
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator

ROOT = Path(__file__).resolve().parent
REPS = 50000
SEED = 386172

def accumulate(acc, near_d, far_d, last_d, near_c, far_c, last_c):
    total_d = near_d + far_d
    total_c = near_c + far_c
    coarse = 100 * (far_d / total_d - far_c / total_c)
    mask = (far_d > 0) & (far_c > 0)
    fine = 100 * (last_d / np.maximum(far_d, 1) - last_c / np.maximum(far_c, 1))
    acc[0] += coarse
    acc[1] += mask
    acc[2] += coarse * mask
    acc[3] += fine * mask

def summarize(acc, n):
    return np.array([acc[0] / n, acc[2] / acc[1], acc[3] / acc[1],
                     (acc[2] - acc[3]) / acc[1]])

def main():
    raw = pd.read_table(ROOT / "source_data/fetal_sorted_liver_counts.tsv")
    cells = raw.loc[raw.sorting.eq("P1 gate, DLK+")].copy()
    rng = np.random.default_rng(SEED)
    null_sum = np.zeros((4, REPS))
    observed_sum = np.zeros((4, 1))
    records = []
    for _, cell in cells.iterrows():
        c = np.array([cell.C_042 + cell.C_045, cell.C, cell.C2], dtype=int)
        d = np.array([cell.D_042 + cell.D_045, cell.D, cell.D2], dtype=int)
        if min(d.sum(), c.sum()) == 0:
            continue
        totals = c + d
        sim_d = rng.multivariate_hypergeometric(totals, d.sum(), size=REPS)
        sim_c = totals - sim_d
        accumulate(null_sum, sim_d[:,0], sim_d[:,1:].sum(axis=1), sim_d[:,2],
                   sim_c[:,0], sim_c[:,1:].sum(axis=1), sim_c[:,2])
        accumulate(observed_sum, d[0], d[1:].sum(), d[2], c[0], c[1:].sum(), c[2])
        records.append([cell.external_id, cell["embryonic day"], *d, *c])
    counts = pd.DataFrame(records, columns=["run","stage","D_near","D","D2","C_near","C","C2"])
    counts.to_csv(ROOT/"cell_randomization_counts.tsv",sep="\t",index=False)
    assert (null_sum[1] > 0).all()
    observed = summarize(observed_sum, len(counts))[:,0]
    simulated = summarize(null_sum, len(counts))
    labels = ["Unrestricted pair contrast", "Matched pair contrast", "Matched six-base contrast", "Matched difference"]
    results = []
    for label, obs, sim in zip(labels, observed, simulated):
        lo, med, hi = np.quantile(sim,[.025,.5,.975])
        upper = (1 + (sim >= obs-1e-10).sum())/(1+REPS)
        lower = (1 + (sim <= obs+1e-10).sum())/(1+REPS)
        results.append([label, obs, lo, med, hi, min(1.,2*min(lower,upper))])
    out = pd.DataFrame(results,columns=["contrast","observed","null_low","null_median","null_high","p_two_sided"])
    out.to_csv(ROOT/"cell_randomization.tsv",sep="\t",index=False)
    print(len(cells),len(counts),int(observed_sum[1,0]),np.quantile(null_sum[1],[.025,.5,.975]))
    print(out.to_string(index=False))
    plt.rcParams.update({"pdf.fonttype":42,"font.family":"DejaVu Sans","font.size":9,
                         "axes.spines.top":False,"axes.spines.right":False})
    fig,axes = plt.subplots(2,2,figsize=(7,4.7),layout="constrained",sharex=True)
    bins = np.arange(2*np.floor(min(simulated.min(), observed.min())/2),
                     2*np.ceil(max(simulated.max(), observed.max())/2)+3, 2)
    for i,(ax,sim,obs,label) in enumerate(zip(axes.flat,simulated,observed,labels)):
        ax.hist(sim,bins=bins,density=False,color="#A6BFCD",edgecolor="white",linewidth=.3)
        ax.axvline(np.median(sim),color="#244454",ls="--",lw=1.5,label="Null median")
        ax.axvline(obs,color="#A14323",lw=2,label="Observed")
        display = ["Farther pair, all cells", "Farther pair, coverage-selected", "Last acceptor, coverage-selected", "Farther-pair minus last-acceptor contrast"]
        label = display[i] if i < 3 else "Paired contrast (b minus c)"
        ax.set_title(f"{'abcd'[i]}   {label}",loc="left",fontsize=9.6,fontweight="bold",pad=16)
        ax.text(0,1.015,f"Observed {obs:.1f} pp  |  Null median {np.median(sim):.1f} pp",
                transform=ax.transAxes,va="bottom",fontsize=7.8)
        ax.yaxis.set_major_locator(MaxNLocator(3, integer=True))
        if i%2==0:
            ax.set_ylabel("Randomizations")
        if i>=2:
            ax.set_xlabel("Difference (percentage points)")
        if i==0:
            ax.legend(frameon=False,fontsize=8,loc="upper right")
    fig.savefig(ROOT/"cell_randomization.pdf")
    plt.close(fig)

if __name__=="__main__":
    main()
