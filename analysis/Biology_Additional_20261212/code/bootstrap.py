from base import *
import warnings
rng=np.random.default_rng(20261018)
old=sheet(4,4).query('endpoint=="OS"')
ans=[];fail=[]
g=data('TCGA','OS');meta={'Clinical':[],'+ L':['L'],'+ M':['M'],'+ MLI':['MLI'],'+ L + M':['L','M']}
for rec in old.itertuples():
 seeds=rng.integers(1000000000,size=200)
 if rec.model not in meta:continue
 X=g[['OS_time','OS']+C+meta[rec.model]];fit=CoxPHFitter().fit(X,'OS_time','OS')
 v=concordance_index(X.OS_time,-fit.predict_partial_hazard(X),X.OS)
 opt=[]
 for seed in seeds:
  u=X.sample(len(X),replace=True,random_state=int(seed))
  with warnings.catch_warnings(record=True) as msgs:
   warnings.simplefilter('always')
   m=CoxPHFitter().fit(u,'OS_time','OS')
   s=concordance_index(u.OS_time,-m.predict_partial_hazard(u),u.OS)
   w=concordance_index(X.OS_time,-m.predict_partial_hazard(X),X.OS)
   opt.append(s-w)
   for msg in msgs:fail.append(dict(model=rec.model,warning=str(msg.message)))
 corr=v-np.mean(opt)
 ans.append(dict(model=rec.model,n=len(X),boot=len(opt),app_new=v,app_old=rec.C_apparent,adjusted_new=corr,adjusted_old=rec.C_optimism_corrected,abs_diff=abs(corr-rec.C_optimism_corrected),same3=round(corr,3)==round(rec.C_optimism_corrected,3)))
 print(ans[-1],flush=True)
dump(ans,'S4d_boot_recheck')
if fail:dump(fail,'S4d_warnings')
