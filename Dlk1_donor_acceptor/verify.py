"""Verify headline manuscript claims, displayed figure files and reference destinations."""
from pathlib import Path
import re
import subprocess
import sys
import numpy as np
import pandas as pd
import pymupdf

root=Path(__file__).resolve().parent
source=root/"source_data"
subprocess.run([sys.executable, str(source / "verify_expanded_gates.py")], check=True)
inserts = pd.read_table(source / "fetal_junction_footprint_inserts.tsv")
counts = pd.read_table(source / "fetal_junction_footprint_counts.tsv")
footprint_counts = counts.query("type == 'footprint'").set_index("run")[["C2", "D2"]]
observed_counts = inserts.pivot_table(index="run", columns="junction", values="read_count", aggfunc="sum")
pd.testing.assert_frame_equal(observed_counts, footprint_counts, check_names=False)
cds = "".join((source / "dlk1_mouse_A_cds.fa").read_text().splitlines()[1:])
for hit in inserts.itertuples():
    donor = {"C2": 690, "D2": 630}[hit.junction]
    product = cds[:donor] + cds[915:]
    start = hit.cds_start_0based
    assert start + 8 <= donor <= start + hit.length_nt - 8
    assert product[start:start + hit.length_nt] == hit.coding_orientation_insert
d2 = inserts.query("junction == 'D2'")
assert set(d2.length_nt) == {29}
assert all({615,618} <= set(group.cds_start_0based) for _, group in d2.groupby("run"))
scores = pd.read_table(source / "fetal_donor_score_inputs.tsv")
assert list(scores.donor_9mer) == [cds[627:636], cds[627:632] + "T" + cds[633:636], cds[627:635] + "T"]
assert all(scores.matrix_key == scores.donor_9mer.str[:3] + scores.donor_9mer.str[5:])
assert np.allclose(scores.score_bits, np.log2(scores.matrix_weight * .9896 * .9884 / (.23 * .27)))
assert list(scores.score_bits.round(2)) == [8.69, 1.83, 10.90]
data=pd.read_table(source/"fetal_donor_acceptor_pairs.tsv")
assert data.groupby("cohort").size().to_dict()=={"ENCODE":14,"Cardoso-Moreira":18,"sorted":16}
far_c=data.C+data.C2
far_d=data.D+data.D2
def share(far,near):
    return far/(far+near)
p_c=share(far_c,data.C_042+data.C_045)
p_d=share(far_d,data.D_042+data.D_045)
assert np.allclose(100*(p_d-p_c),data.pair_difference) and (p_d>p_c).all()
assert (data.pair_term>data.within_term).sum()==(data.pair_term.abs()>data.within_term.abs()).sum()==47
coverage = pd.read_table(source / "figure6_library_coverage.tsv")
eligible_far = coverage[["C_far", "D_far"]].min(axis=1).ge(20)
assert np.array_equal(eligible_far, coverage.passes)
assert len(coverage) == 74 and eligible_far.sum() == 43
assert set(coverage.loc[eligible_far, "sample"]) < set(data["sample"])
late_organ = coverage[coverage.series.eq("Cardoso-Moreira") & coverage.day.ge(16.5)]
assert len(late_organ) == 12 and not late_organ.passes.any()
assert late_organ.loc[late_organ["sample"].isin(data["sample"]), "day"].tolist() == [16.5]
inventory=pd.read_table(source/"dlk1_prenatal_inventory_audit.tsv")
assert len(inventory)==132 and inventory.biosample.is_unique
liver=inventory.loc[inventory.tissue.eq("liver") & inventory.second_eligible]
assert set(liver.biosample)==set(data.loc[data.cohort.eq("ENCODE"),"sample"])
assert set(liver[liver.age.eq(18)].strain)=={"C57BL/6J"} and liver.age.eq(18).sum()==2
paired=pd.read_table(root/"paired_cell_contrasts.tsv").iloc[-1]
assert round(paired.odds,2)==3.35 and round(paired.low,2)==1.16 and round(paired.high,2)==11.02
# Independently recover the observed equal-cell contrasts from the original eight routes.
original=pd.read_table(source/"fetal_sorted_liver_counts.tsv")
single=original.loc[original.sorting.eq("P1 gate, DLK+")].set_index("external_id")
d_far=single.D+single.D2
c_far=single.C+single.C2
d_total=d_far+single.D_042+single.D_045
c_total=c_far+single.C_042+single.C_045
both=(d_total>0)&(c_total>0)
paired_far=(d_far>0)&(c_far>0)
assert (len(single),both.sum(),paired_far.sum())==(251,76,69)
pair=100*(d_far/d_total-c_far/c_total)
fine=100*(single.D2/d_far-single.C2/c_far)
stats=pd.read_table(root/"cell_randomization.tsv")
observed=[pair[both].mean(),pair[paired_far].mean(),fine[paired_far].mean(),
          (pair-fine)[paired_far].mean()]
assert np.allclose(stats.observed,observed)
# Factor the multivariate null into two univariate hypergeometric draws,
# using a different seed and repeating the matched-cell eligibility rule.
rng=np.random.default_rng(1405)
replicates=15000
tally=np.zeros((4,replicates))
for run in single.index[both]:
    n_d,n_c=d_total[run],c_total[run]
    n_far=d_far[run]+c_far[run]
    n_last=single.D2[run]+single.C2[run]
    drawn=rng.hypergeometric(n_far,n_d+n_c-n_far,n_d,size=replicates)
    last=np.zeros(replicates,dtype=int)
    keep=drawn>0
    if n_far and keep.any():
        last[keep]=rng.hypergeometric(n_last,n_far-n_last,drawn[keep])
    other=n_far-drawn
    matched=(drawn>0)&(other>0)
    first=100*(drawn/n_d-other/n_c)
    second=100*(last/np.maximum(drawn,1)-(n_last-last)/np.maximum(other,1))
    tally+=np.array([first,matched,matched*first,matched*second])
count,pair_sum,fine_sum=tally[1:]
sim=np.array([tally[0]/both.sum(),pair_sum/count,fine_sum/count,(pair_sum-fine_sum)/count])
assert np.allclose(np.quantile(sim,[.025,.5,.975],axis=1).T,
                   stats[["null_low","null_median","null_high"]],atol=.65)
atlas=pd.read_table(root/"atlas_contrasts.tsv")
assert (atlas.delta>0).tolist()==[True]*6+[False] and (atlas.fine>0).all()
assert (atlas.between_term>atlas.fine_term).sum()==5 and round(atlas.delta.median(),2)==12.93
assert round(atlas.iloc[-1].delta,2)==-.55
names=set(atlas.external_id)
assert not (names&set(pd.read_table(source/"dlk1_independent_junctions.tsv.gz").external_id))
assert not (names&set(pd.read_table(source/"fetal_sorted_liver_counts.tsv").external_id))
assert not (set(atlas.rail_id)&set(pd.read_table(source/"dlk1_encode_junctions.tsv.gz").rail_id))
reads=pd.read_table(root/"long_read_routes.tsv").query("capture=='pre'")
assert (len(reads[reads.route.str.startswith("D")]),reads.route.isin(["D","D2"]).sum())==(28,27)
assert (len(reads[reads.route.str.startswith("C")]),reads.route.isin(["C","C2"]).sum())==(373,281)
for file,n,total in [("independent_cell_junctions.tsv",476,15534111),
                     ("hepatic_cell_junctions.tsv",40,20915474)]:
    d=pd.read_table(root/file)
    assert len(d)==n and d.reads.sum()==total and not d.filter(regex=r"^D").to_numpy().any()
    assert d.filter(regex=r"^C").to_numpy().sum()==2
raw=pd.read_table(root/"complete_raw_validation.tsv")
bulk=raw[raw.group=="Whole liver"].set_index("run").sort_index()
assert len(bulk)==6 and bulk.reads.sum()==137788876
assert tuple(bulk[["D_far","D_total","C_far","C_total"]].sum())==(58,59,176,262)
cols=["D_042","D_045","D","D2","C_042","C_045","C","C2"]
anchor=pd.read_table(root/"bulk_anchor_sensitivity.tsv").query("anchor==20").set_index("run").sort_index()
assert anchor.index.equals(bulk.index) and (anchor[cols].values==bulk[cols].values).all()
cells=raw[raw.group=="Single cell"].set_index("run")
assert cells.fragments.sum()==35563549 and cells.D_total.sum()==0 and cells.C_total.sum()==14
selection=pd.read_table(root/"full_depth_cell_selection.tsv")
assert len(cells)==10 and set(cells.index)==set(selection.run_accession)
assert all(len(value.split(";"))==2 for value in selection.fastq_md5)
hits=pd.read_table(root/"full_depth_cell_read_hits.tsv")
for run,r in cells.iterrows():
    groups=hits[hits.run==run].groupby("fragment").route.unique()
    valid=[routes[0] for routes in groups if len(routes)==1]
    assert all(valid.count(route)==r[route] for route in cols)
    assert len(groups)-len(valid)==r.conflicting_fragments
patch=pd.read_table(root/"fetal_atlas_patch.tsv")
assert len(patch)==15 and round(100*patch.patch_to_primary.min(),2)==99.68
tex=(root/"article.tex").read_text("utf8")
for section in re.findall(r"\\input\{([^}]+)\}",tex):
    tex=tex.replace(r"\input{"+section+"}",(root/(section+".tex")).read_text("utf8"))
keys={k for group in re.findall(r"\\cite\{([^}]+)\}",tex) for k in group.split(",")}
expected_figures=re.findall(r"\\includegraphics\[[^]]+\]\{([^}]+)\}",tex)
with pymupdf.open(root/"article.pdf") as pdf:
    assert {"cite."+k for k in keys}=={k for k in pdf.resolve_names() if k.startswith("cite.")}
    assert len(keys)>=60
    embedded=[pdf.xref_stream(xref).strip() for page in pdf
              for xref,_,parent,_ in page.get_xobjects() if not parent]
    assert len(expected_figures)==len(embedded)
    for path,stream in zip(expected_figures,embedded):
        with pymupdf.open(root/path) as original:
            assert original[0].read_contents().strip()==stream,path
    text=" ".join(" ".join(page.get_text().split()) for page in pdf)
    for phrase in ["3.81","3.35","12.93","10,515","GSE90047","137,788,876","Robin Gounder","Samuel Schmidt",
                   "3.07 in 45","3.47","1.33","109,137,992","Cornell University","Vaionex Corporation","Keywords"]:
        assert phrase in text,phrase
    print(len(pdf),"pages,",len(embedded),"verified vector figures,",len(keys),"resolved sources")
