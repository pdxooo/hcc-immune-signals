from base import *
from run_incremental import cv_run
from cox_engine import cindex
model=[];contr=[];checks=[]
for ci,c in enumerate(allc):
 for ep in ['OS']+([E[c]] if c in F else []):
  p=A/'core'/f'{c}_{ep}_clinical';old=np.load(str(p)+'_bootstrap.npz');fold=pd.read_csv(str(p)+'_folds.csv',index_col=0)
  d=score(c,data(c,ep)).sort_values(ep+'_time',ascending=False,kind='stable')
  assert d.index.equals(fold.index)
  n=len(d);t0=d[ep+'_time'].to_numpy(float);ev=d[ep].to_numpy(float)
  fs=[fold[x].to_numpy() for x in fold]
  xs=[np.ascontiguousarray(d[C+['LYM']].to_numpy(float)),np.ascontiguousarray(d[C+['L']].to_numpy(float))]
  pt,fail=cv_run(xs,t0,ev,fs,np.ones(n));assert not fail
  ix=old['models'].tolist().index('L')
  assert np.isclose(pt[1],old['point'][ix])
  rng=np.random.default_rng(20261028+ci*1000+['OS','PFI','REC','RFS'].index(ep)*100+50000)
  boots=[]
  for b in range(500):
   w=np.bincount(rng.integers(n,size=n),minlength=n).astype(float)
   v,fail=cv_run(xs[:2] if b<5 else xs[:1],t0,ev,fs,w)
   if b<5:assert abs(v[1]-old['scores'][b,ix])<1e-9
   assert not fail
   boots.append(v[0])
  lo,hi=np.quantile(boots,[.025,.975])
  g=CoxPHFitter().fit(d[C+['LYM',ep,ep+'_time']],ep+'_time',ep).summary.loc['LYM']
  meta=dict(cohort=c,endpoint=ep,n=n,events=int(ev.sum()))
  model.append(dict(**meta,model='clinical_LYM',CV_C=pt[0],CV_lo=lo,CV_hi=hi,HR=g['exp(coef)'],lo=g['exp(coef) lower 95%'],hi=g['exp(coef) upper 95%']))
  for j,k in enumerate(old['models']):
   dist=np.asarray(boots)-old['scores'][:,j]
   lo,hi=np.quantile(dist,[.025,.975])
   contr.append(dict(**meta,comparison='LYM minus '+str(k),delta_C=pt[0]-old['point'][j],lo=lo,hi=hi,n_boot=len(boots)))
  print(c,ep,'ok',flush=True)
dm=dump(model,'LYM_CV');dd=dump(contr,'LYM_CV_differences')
check=prev('cohort_HRs_6').query('term=="LYM_module_z"').merge(dm,on=['cohort','endpoint'])
assert len(check)==8 and abs(check.HR_x-check.HR_y).max()<1e-5
print(dd.query('comparison=="LYM minus Classes" and endpoint=="OS"').round(3).to_string(index=False))
