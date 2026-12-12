import numpy as np
from scipy.stats import binomtest
import sys,pandas as pd
from pathlib import Path
a=Path(__file__).resolve().parent
papers=[a.parents[1]/'output/manuscripts/DLK1'/('Dlk1_'+x) for x in ('print','donor_acceptor_print','adipogenesis','distal_RNA')]
sys.dont_write_bytecode=True
sys.path.insert(0,str(papers[1]/'source_data'))
from verify_expanded_gates import conditional
q=pd.read_table(papers[2]/'source_data/adipocyte_samples.tsv').query("condition=='control' and hours in [0,48]").copy()
ss=sorted(set(q.query("hours==0").study)&set(q.query("hours==48").study));q=q[q.study.isin(ss)]
q['DF']=q.D+q.D2;q['DN']=q.D_042+q.D_045;q['CF']=q.C+q.C2;q['CN']=q.C_042+q.C_045
def getcond(b,columns=['DF','DN','CF','CN']):
 return np.asarray(conditional(b[columns].to_numpy(dtype=int)))
g=q.groupby(['study','hours'],as_index=False)[['DF','DN','CF','CN','D2','D','C2','C','C_195','up4']].sum()
g['delta_pp']=100*(g.DF/(g.DF+g.DN)-g.CF/(g.CF+g.CN))
g['or_half']=(g.DF+.5)*(g.CN+.5)/((g.DN+.5)*(g.CF+.5))
from scipy.stats import hypergeom
g['fine_delta_pp']=100*(g.D2/g.DF-g.C2/g.CF)
g.to_csv(a/'donor_study.tsv',sep='\t',index=False)
assert len(ss)==8 and len(q)==30 and q.run_accession.is_unique
assert (q.DF+q.DN==q.D_n).all() and (q.CF+q.CN==q.C_n).all()
extra=pd.read_table(papers[2]/'source_data/adipocyte_samples.tsv').query("condition=='control' and hours==0 and study not in @ss").copy()
extra['DF']=extra.D+extra.D2;extra['DN']=extra.D_042+extra.D_045;extra['CF']=extra.C+extra.C2;extra['CN']=extra.C_042+extra.C_045
def null_positive(group,cols):
    # Probability of a positive pooled difference with fixed margins per library and no association.
    h=np.array([1.]);dfa=dna=cfa=cna=0
    for A,B,C,D in group[cols].values:
        if A+B+C+D>0:h=np.convolve(h,hypergeom.pmf(np.arange(A+B+1),A+B+C+D,A+C,A+B))
        dfa+=A;dna+=B;cfa+=C;cna+=D
    assert np.isclose(h.sum(),1)
    return sum(h[np.arange(len(h))*(dfa+dna+cfa+cna)>(dfa+dna)*(dfa+cfa)])
records=[]
for contrast,cols in [('pair',['DF','DN','CF','CN']),('six_bp',['D2','D','C2','C'])]:
 for name,b in [('baseline',q[q.hours==0]),('48h',q[q.hours==48]),('pooled',q),('other_baseline',extra)]+[('omit_'+study,q[q.study!=study]) for study in ss]:
    vals=getcond(b,cols)
    A,B,C,D=b[cols].sum().values
    counts=b.groupby('study')[cols].sum()
    pos=(counts[cols[0]]*counts[cols[3]]>counts[cols[1]]*counts[cols[2]]).sum()
    p=np.prod([null_positive(group,cols) for study,group in b.groupby('study')]) if name in ['baseline','48h','other_baseline'] else np.nan
    records.append([contrast,name,len(b),len(counts),pos if not np.isnan(p) else np.nan,*vals,A,B,C,D,p])
res=pd.DataFrame(records,columns=['contrast','subset','libraries','studies','positive_studies','informative_libraries','OR','low','high','D_target','D_other','C_target','C_other','null_probability_all_positive'])
res.to_csv(a/'donor_checks.tsv',sep='\t',index=False)
print(res[~res.subset.str.startswith('omit')].round(5).to_string(index=False))

