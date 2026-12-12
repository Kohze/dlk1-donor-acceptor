"""Summarize complete-depth raw-read validation without changing the coverage rule."""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.special import logsumexp
from scipy.optimize import brentq
from scipy.stats import hypergeom

root=Path(__file__).resolve().parent

def condition(rows):
    pmf=np.array([1.])
    total=0
    strata=0
    for r in rows.itertuples():
        draws=r.D_total
        M=r.C_total+draws
        K=r.C_far+r.D_far
        if not (0<draws<M and 0<K<M):
            continue
        strata+=1
        pmf=np.convolve(pmf,hypergeom.pmf(np.arange(min(K,draws)+1),M,K,draws))
        total+=r.D_far
    if not strata:
        return "The coverage was insufficient to estimate a within-cell odds ratio."
    k=np.flatnonzero(pmf)
    logp=np.log(pmf[k])
    def dist(beta):
        x=logp+beta*k
        return np.exp(x-logsumexp(x))
    lo=0.0 if total==k[0] else np.exp(brentq(lambda b:dist(b)[k>=total].sum()-.025,-60,60))
    hi=np.inf if total==k[-1] else np.exp(brentq(lambda b:dist(b)[k<=total].sum()-.025,-60,60))
    if total==k[-1]:
        estimate="unbounded above"
    elif total==k[0]:
        estimate="zero"
    else:
        estimate=f"{np.exp(brentq(lambda b:dist(b)@k-total,-60,60)):.2f}"
    upper=r"$\infty$" if np.isinf(hi) else f"{hi:.2f}"
    unit="stratum" if strata==1 else "strata"
    return (f"Conditioning on the margins of {strata} informative {unit} gave a common "
            f"D-versus-C farther-pair odds ratio of {estimate} (exact 95\\% interval {lo:.2f} to {upper}).")

bulk=pd.read_table(root/"independent_bulk_junctions.tsv").sort_values("title")
cells=pd.read_table(root/"full_depth_cell_junctions.tsv").sort_values("preparation")
selection=pd.read_table(root/"full_depth_cell_selection.tsv")
assert len(bulk)==6 and len(cells)==10 and set(cells.run)==set(selection.run_accession)
rows=[]
for group,data in [("Whole liver",bulk),("Single cell",cells)]:
    data=data.copy()
    for donor in ["D","C"]:
        data[donor+"_far"]=data[donor]+data[donor+"2"]
        data[donor+"_total"]=data[donor+"_far"]+data[donor+"_042"]+data[donor+"_045"]
    data["eligible"]=(data.D_total>=20)&(data.C_total>=20)
    data["delta"]=100*(data.D_far/data.D_total-data.C_far/data.C_total)
    rows.append(data.assign(group=group))
b,c=rows
allrows=pd.concat(rows,ignore_index=True)
allrows.to_csv(root/"complete_raw_validation.tsv",sep="\t",index=False)
def threshold(d):
    return f"{int(d.eligible.sum())} of {len(d)}"

text=r"\subsection{Complete FASTQ checks in whole liver and selected cells}"+"\n\n"
text+=(f"We screened the complete single-end FASTQs from all six wild-type whole fetal liver libraries in "
       f"GSE142226 ({b.reads.sum():,} reads, E14.5).\\cite{{eto2}} The sequence rule recovered "
       f"{int(b.D_total.sum())} D-donor and {int(b.C_total.sum())} C-donor reads. Of these, {int(b.D_far.sum())} D and {int(b.C_far.sum())} C reads reached the farther pair. "
       f"Only {threshold(b)} libraries reached the original twenty-read minimum at both donors. "
       +condition(b)+" This interval quantifies read sampling within the observed libraries.\n\n")
assert (b.delta>0).all() and b.eligible.sum()==1
eligible=b[b.eligible].iloc[0]
text+=(f"The farther-pair difference was positive in each library. In the qualifying library "
       f"({eligible.run}) it was {eligible.delta:.2f} percentage points "
       f"({eligible.D_far}/{eligible.D_total} at D and {eligible.C_far}/{eligible.C_total} at C). ")
anchor=pd.read_table(root/"bulk_anchor_sensitivity.tsv").set_index(["anchor","run"]).sort_index()
columns=["reads","C_042","C_045","C","C2","D_042","D_045","D","D2"]
assert anchor.loc[20,columns].equals(b.set_index("run")[columns].sort_index())
short=anchor.loc[12].copy()
for donor in ["D","C"]:
    short[donor+"_far"]=short[donor]+short[donor+"2"]
    short[donor+"_total"]=short[donor+"_far"]+short[donor+"_042"]+short[donor+"_045"]
delta=100*(short.D_far/short.D_total-short.C_far/short.C_total)
good=(short.D_total>=20)&(short.C_total>=20)
text+=(f"As a sensitivity analysis, twelve exact high-quality bases per side recovered "
       f"{int(short.D_total.sum())} D-donor reads. The difference was positive in {int((delta>0).sum())} "
       f"of 6 libraries. The number reaching the same depth threshold was {int(good.sum())}. The eight shorter "
       "junction words had no exact match in continuous mm10 DNA or annotated RNA of a different M21 "
       "gene. An independent implementation reproduced every twenty-base-anchor count.\n\n")
text+=(f"To check whether prefix sampling accounted for sparse recovery in GSE87795, we separately selected "
       f"the cell with the highest deposited Dlk1 gene-level FPKM in each of the ten fetal preparations, "
       f"before screening its complete paired-end files. Across {c.fragments.sum():,} read pairs, "
       f"{int(c.D_total.sum())} fragments supported donor D and {int(c.C_total.sum())} supported donor C. "
       f"Each fragment counted once even if both mates identified its junction. "
       +condition(c)+" Selection enriched for Dlk1 expression and cannot estimate how frequently the association occurs among unselected liver cells. "
       r"Table~\ref{tab:complete} reports all six libraries and ten cells."+"\n\n")
text+=r"""\begin{table}[htbp]\centering\small
\caption{\textbf{Full-file coverage of the eight frozen junctions.} Numerators count farther-pair fragments; denominators count all four acceptors at the indicated donor. The last column reports the percentage-point contrast only for units reaching twenty fragments per donor. E14.5 whole-liver samples are bulk libraries. Each single-cell row identifies a preparation by stage and replicate and contains one cell selected by total Dlk1 expression.}\label{tab:complete}
\begin{tabular}{llllr}
\hline
Material & Library or preparation & D farther/total & C farther/total & Difference \\
\hline
"""
for r in allrows.itertuples():
    label=r.title if r.group=="Whole liver" else r.preparation.replace(", biological replicate "," rep. ")
    delta=f"{r.delta:+.1f}" if r.eligible else "---"
    text+=f"{r.group} & {label} & {r.D_far}/{r.D_total} & {r.C_far}/{r.C_total} & {delta} "+r"\\"+"\n"
text+=r"\hline\end{tabular}\end{table}"+"\n"
(root/"raw_validation.tex").write_text(text,"utf8")
print(text[:2000])
