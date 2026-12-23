from pathlib import Path
import os
for k in ['OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS']:os.environ[k]='1'
import numpy as np,pandas as pd,json,time
from sksurv.linear_model import CoxPHSurvivalAnalysis
from sksurv.metrics import concordance_index_censored
from cox_engine import fit,baseline,survival_at,cindex
from run_transport import time_metrics
from sksurv.metrics import brier_score,cumulative_dynamic_auc
OUT=Path(__file__).resolve().parents[1]
rng=np.random.default_rng(83);rows=[]
for cohort in ['TCGA','GSE14520','GSE76427','CHCC-HBV','LIRI-JP']:
 d=pd.read_csv(OUT/'inputs'/f'{cohort}_analysis.csv')
 cols=['stage_II','stage_III_IV','age_10y','female','L','M']
 d=d.loc[d.OS_time.gt(0),cols+['OS_time','OS']].dropna();x=d[cols].to_numpy();t=d.OS_time.to_numpy();e=d.OS.to_numpy()
 for replicate in range(3):
  ix=np.arange(len(t)) if replicate==0 else rng.integers(len(t),size=len(t))
  xx=x[ix];tt=t[ix];ee=e[ix];mu=xx.mean(axis=0);sd=xx.std(axis=0);sd[sd<1e-10]=1
  y=np.array(list(zip(ee.astype(bool),tt)),dtype=[('event','?'),('time','f8')])
  ref=CoxPHSurvivalAnalysis(alpha=1.,ties='breslow',tol=1e-10,n_iter=100).fit((xx-mu)/sd,y)
  w=np.bincount(ix,minlength=len(t)).astype(float);b,center,status=fit(x,t,e,w)
  err=float(np.max(abs(b-ref.coef_/sd)));assert status==0 and err<1e-5,(cohort,replicate,err,status)
  ci=cindex(tt,ee,xx@b);refci=concordance_index_censored(ee.astype(bool),tt,xx@b)[0]
  assert abs(ci-refci)<1e-9
  rows.append({'cohort':cohort,'replicate':replicate,'coef_max_abs_error':err,'C_abs_error':abs(ci-refci),'converged':status==0})
  if replicate==0:
   bt,bh=baseline(x,t,e,b,center);tm=365.25*3
   s=survival_at(x,b,center,bt,bh,tm);sr=np.array([f(tm) for f in ref.predict_survival_function((x-mu)/sd)])
   assert np.max(abs(s-sr))<1e-6
   # Independently validate target-distribution IPCW against sksurv on same population.
   auc,bs=time_metrics(t,e,x@b,s,tm);ra=cumulative_dynamic_auc(y,y,x@b,np.array([tm]))[0][0];rb=brier_score(y,y,s[:,None],np.array([tm]))[1][0]
   rows[-1].update(survival_abs_error=float(np.max(abs(s-sr))),AUC_abs_error=abs(auc-ra),Brier_abs_error=abs(bs-rb))
   assert abs(auc-ra)<1e-9 and abs(bs-rb)<1e-9,(cohort,auc,ra,bs,rb)
pd.DataFrame(rows).to_csv(OUT/'engine_validation.csv',index=False)
print(pd.DataFrame(rows).to_string(index=False))
start=time.time()
for i in range(100):fit(x,t,e)
print('seconds_per_fit',(time.time()-start)/100)
