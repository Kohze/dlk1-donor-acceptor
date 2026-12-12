"""Exploratory comparison of E17.5 and E18.5 after inspecting the external atlas."""
from pathlib import Path
import pandas as pd

root=Path(__file__).resolve().parent
source=root/"source_data"
data=pd.read_table(source/"dlk1_independent_junctions.tsv.gz")
data=data.query("tissue=='liver' and age in ['E17.5','E18.5']")
names={(left,right):donor+tag for left,donor in [(109459833,"D"),(109459893,"C")]
       for right,tag in [(109460042,"_042"),(109460045,"_045"),(109460111,""),(109460117,"2")]}
data["route"]=[names.get(edge) for edge in zip(data.intron_start1,data.intron_end1)]
cardoso=data.pivot_table(index=["unit","age"],columns="route",values="reads",aggfunc="sum",
                         fill_value=0).reindex(columns=list(names.values()),fill_value=0).reset_index()
sorted_liver=pd.read_table(source/"fetal_sorted_liver_counts.tsv").query("platform=='GPL13112'").copy()
sorted_liver["age"]=sorted_liver.title.str.split("#").str[0]
sorted_liver=sorted_liver[sorted_liver.age.isin(["E17.5","E18.5"])].rename(columns={"geo_accession":"unit"})
atlas=pd.read_table(root/"atlas_contrasts.tsv").rename(columns={"stage":"age","external_id":"unit"})
atlas=atlas[atlas.age.isin(["E17.5","E18.5"])]
out=pd.concat([cardoso.assign(cohort="Cardoso-Moreira"),sorted_liver.assign(cohort="sorted"),atlas.assign(cohort="Gong")],
              ignore_index=True)[["cohort","unit","age",*names.values()]]
for donor in ["D","C"]:
    far=out[donor]+out[donor+"2"]
    out[donor+"_total"]=far+out[donor+"_042"]+out[donor+"_045"]
    out[donor+"_far_pct"]=100*far/out[donor+"_total"]
out["delta"]=out.D_far_pct-out.C_far_pct
out["eligible"]=out.D_total.ge(20)&out.C_total.ge(20)
out.to_csv(root/"late_stage_comparison.tsv",sep="\t",index=False)
print(out[["cohort","unit","age","D_total","C_total","delta","eligible"]].round(1).to_string(index=False))
