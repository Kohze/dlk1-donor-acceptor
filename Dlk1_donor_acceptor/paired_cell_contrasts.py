"""Compare the two dependent donor contrasts in the same sorted-cell collection."""
from pathlib import Path
import numpy as np
import pandas as pd

root = Path(__file__).resolve().parent
raw = pd.read_table(root/"source_data/fetal_sorted_liver_counts.tsv")
cells = raw[raw.sorting.eq("P1 gate, DLK+")].copy().reset_index(drop=True)
assert len(cells)==251

def cross_products(a,b,c,d):
    n=a+b+c+d
    with np.errstate(invalid="ignore",divide="ignore"):
        return np.nan_to_num(a*d/n),np.nan_to_num(b*c/n)

cf=cells.C+cells.C2
df=cells.D+cells.D2
cn=cells.C_042+cells.C_045
dn=cells.D_042+cells.D_045
terms=np.column_stack([*cross_products(df,dn,cf,cn),
                       *cross_products(cells.D2,cells.D,cells.C2,cells.C)])
def estimates(x):
    with np.errstate(divide="ignore",invalid="ignore"):
        coarse=x[...,0]/x[...,1]
        fine=x[...,2]/x[...,3]
        return np.stack((coarse,fine,coarse/fine),axis=-1)
observed=estimates(terms.sum(axis=0))
rng=np.random.default_rng(20261204)
reps=20000
sums=np.zeros((reps,4))
for stage,indices in cells.groupby("embryonic day").groups.items():
    indices=np.array(indices)
    for start in range(0,reps,1000):
        chosen=rng.choice(indices,(1000,len(indices)))
        sums[start:start+1000]+=terms[chosen].sum(axis=1)
draws=estimates(sums)
assert np.isfinite(draws).mean(axis=0).min()>.99
records=[]
for i,label in enumerate(["between_pairs","within_far_pair","ratio_of_odds_ratios"]):
    values=draws[:,i];valid=np.isfinite(values)&(values>0)
    lo,hi=np.quantile(values[valid],[.025,.975])
    records.append(dict(contrast=label,odds=observed[i],low=lo,high=hi,finite_positive_draws=valid.sum(),total_draws=reps))
out=pd.DataFrame(records)
out.to_csv(root/"paired_cell_contrasts.tsv",sep="\t",index=False)
print(out.to_string(index=False))
omissions=[]
for stage,indices in cells.groupby("embryonic day").groups.items():
    if not terms[list(indices)].any():
        continue
    kept=np.ones(len(cells),dtype=bool)
    kept[list(indices)]=False
    coarse,fine,ratio=estimates(terms[kept].sum(axis=0))
    omissions.append(dict(omitted_stage=stage,coarse_odds=coarse,fine_odds=fine,ratio=ratio))
omitted=pd.DataFrame(omissions)
omitted.to_csv(root/"paired_cell_stage_omissions.tsv",sep="\t",index=False)
print(omitted.round(3).to_string(index=False))
