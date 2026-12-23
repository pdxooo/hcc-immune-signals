from pathlib import Path
import sys,json
import numpy as np,pandas as pd
from scipy.stats import mannwhitneyu
from statsmodels.stats.multitest import multipletests
import statsmodels.api as sm
from analyze_302495 import bootstrap_auc,score_axes,MARKERS
p=Path(__file__).resolve().parent;o=p/'results';old=p.parent/'public_ici_axes_20261107/additional_L'
d=pd.read_csv(old/'GSE215011_patient_scores.csv',index_col=0)
e=pd.read_csv(old/'GSE215011_marker_FPKM.csv',index_col=0)
print(e.shape,flush=True)
s,a=score_axes(np.log2(e+1),MARKERS)
assert set(s.index)==set(d.index)
assert np.allclose(s.loc[d.index,['L','M','MLI']],d[['L','M','MLI']])
y=(d.response=='R').to_numpy(int);rows=[]
for axis in ['L','M','MLI']:
 x=d[axis].to_numpy(float);r=mannwhitneyu(x[y==1],x[y==0],alternative='two-sided',method='exact')
 lo,hi=bootstrap_auc(x,y);fit=sm.Logit(y,sm.add_constant(x)).fit(disp=False);ci=fit.conf_int()[1]
 rows.append(dict(cohort='GSE215011',endpoint='author_mRECIST_response',score=axis,n=len(y),n_response=int(y.sum()),
  auc_higher_score=r.statistic/25,auc_CI_low=lo,auc_CI_high=hi,MW_two_sided_exact_P=r.pvalue,
  difference_R_minus_NR=x[y==1].mean()-x[y==0].mean(),logistic_OR=np.exp(fit.params[1]),OR_CI_low=np.exp(ci[0]),OR_CI_high=np.exp(ci[1])))
r=pd.DataFrame(rows);r['BH_Q_within_endpoint']=multipletests(r.MW_two_sided_exact_P,method='fdr_bh')[1];r.to_csv(o/'GSE215011_full_axes_response_results.csv',index=False)
d.to_csv(o/'GSE215011_reused_patient_scores.csv')
print(r.to_string(index=False))
