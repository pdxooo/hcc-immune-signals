from base import *
from run_transport import time_metrics
from lifelines import KaplanMeierFitter
from sksurv.metrics import concordance_index_censored
spec=dict(base=[],L=['L'],M=['M'],MLI=['MLI'],L_M=['L','M'],Classes=['Lymphoid-dominant','Myeloid-dominant','Immune-high'],LYM=['LYM'])
names={'base':'Clinical','L':'+ L','M':'+ M','MLI':'+ MLI','L_M':'+ L + M','LYM':'+ LYM module'}
src=score('TCGA',data('TCGA','OS'));s4=sheet(4,4).query('endpoint=="OS"').set_index('model')
fits={};coeff=[];out=[];inputs=[];cal=[];diff=[];rng=np.random.default_rng(202612124);b=2000
for model,cols in spec.items():
 x=src[C+cols+['OS_time','OS']];m=CoxPHFitter().fit(x,'OS_time','OS');fits[model]=m
 if model in names:
  orig=s4.loc[names[model]];app=m.concordance_index_
  paired=concordance_index_censored(x.OS.astype(bool).to_numpy(),x.OS_time.to_numpy(),m.predict_log_partial_hazard(x).to_numpy())
  units=sum(paired[1:4]);assert abs(paired[0]-app)<1e-12 and abs(m.AIC_partial_-orig.AIC_partial)<1e-7
  assert abs(app-orig.C_apparent)*units<=(1.000001 if model=='base' else 1e-6) and abs(orig.C_apparent-orig.optimism-orig.C_optimism_corrected)<1e-8
  inputs.append(dict(model=model,app_rebuilt=app,delta_pairs=(app-orig.C_apparent)*units,comparable=units,ties=paired[3],AIC_error=m.AIC_partial_-orig.AIC_partial,app_old=orig.C_apparent,optimism_from_S4d=orig.optimism,corrected_from_S4d=orig.C_optimism_corrected,n=int(orig.n),events=int(orig.events)))
 for k,val in m.params_.items():coeff.append(dict(model=model,term=k,beta=val,mean=x[k].mean()))
dump(inputs,'S4d_fit_check');dump(coeff,'TCGA_coefficients')
dump(pd.concat([m.baseline_cumulative_hazard_.iloc[:,0].rename(k) for k,m in fits.items()],axis=1).rename_axis('day').reset_index(),'TCGA_baselines')
def ratio(x,y):return np.divide(x,y,out=np.full_like(x,np.nan),where=y>0)
def evaluate(key,name,vec):
 lo,hi=np.nanpercentile(vec[1:],[2.5,97.5])
 return dict(**key,metric=name,estimate=vec[0],lo=lo,hi=hi,boot_ok=np.isfinite(vec[1:]).sum())
for co in allc[1:]:
 d=score(co,data(co,'OS')).sort_values('OS_time');t0=d.OS_time.to_numpy(float);e=d.OS.to_numpy(float);n=len(d)
 W=np.r_[np.ones((1,n)),rng.multinomial(n,np.ones(n)/n,size=b)]
 tm,idx,rev=np.unique(t0,return_index=True,return_inverse=True)
 tot=np.add.reduceat(W,idx,axis=1);de=np.add.reduceat(W*e,idx,axis=1);risk=np.cumsum(tot[:,::-1],axis=1)[:,::-1]
 kg=np.cumprod(1-np.divide(tot-de,risk-de,out=np.zeros_like(de),where=risk>de),axis=1)
 ks=np.cumprod(1-np.divide(de,risk,out=np.zeros_like(de),where=risk>0),axis=1)
 pairs=((t0[:,None]<t0[None,:])|((t0[:,None]==t0[None,:])&(e[None,:]==0)))&(e[:,None]==1);pairs=pairs.astype(float)
 den=((W@pairs)*W).sum(1)
 values={}
 for model,m in fits.items():
  key=dict(cohort=co,n=n,deaths=int(e.sum()),model=model)
  x=d[C+spec[model]];lp=m.predict_log_partial_hazard(x).to_numpy()
  q=lp[:,None]-lp[None,:];ordr=(q>1e-8)+0.5*(np.abs(q)<=1e-8)
  vv={'C':ratio(((W@(pairs*ordr))*W).sum(1),den)}
  assert np.isclose(vv['C'][0],concordance_index_censored(e.astype(bool),t0,lp)[0],atol=1e-8)
  slope=CoxPHFitter().fit(pd.DataFrame({'t':t0,'E':e,'lp':lp}),'t','E').summary.loc['lp']
  cal.append(dict(**key,slope=slope.coef,lo=slope['coef lower 95%'],hi=slope['coef upper 95%']))
  for y in [1,3]:
   h=y*365.25;j=np.searchsorted(tm,h,side='right')-1
   probs=m.predict_survival_function(x,times=[h]).to_numpy()[0]
   ev=(t0<=h)&(e>0);ctrl=t0>h
   if ev.sum()<10 or ctrl.sum()<10 or kg[0,j]<=.10:continue
   ew=np.divide(W[:,ev],kg[:,rev[ev]],out=np.zeros_like(W[:,ev]),where=kg[:,rev[ev]]>0)
   cw=W[:,ctrl];ok=(kg[:,j]>0)&(ew.sum(1)>0)&(cw.sum(1)>0)
   auc=ratio(((ew@ordr[np.ix_(ev,ctrl)])*cw).sum(1),ew.sum(1)*cw.sum(1))
   bs=(ew@(probs[ev]**2)+ratio(cw@((1-probs[ctrl])**2),kg[:,j]))/n
   vals={'AUC':auc,'Brier':bs,'predicted':W@(1-probs)/n,'observed':1-ks[:,j]}
   vals['calibration_gap']=vals['predicted']-vals['observed']
   assert np.allclose([auc[0],bs[0]],time_metrics(t0,e,lp,probs,h))
   assert abs(ks[0,j]-KaplanMeierFitter().fit(t0,e).predict(h))<1e-7
   for metric,zv in vals.items():vv[f'{metric}_{y}yr']=np.where(ok,zv,np.nan)
  values[model]=vv
  for k,w in vv.items():out.append(evaluate(key,k,w))
 for m1,m0 in [('L','base'),('MLI','base'),('MLI','L'),('L_M','L'),('Classes','L'),('LYM','Classes'),('LYM','L'),('L_M','MLI')]:
  for metric in values[m1]:
   if metric.startswith(('AUC','C','Brier')):
    diff.append(evaluate(dict(cohort=co,comparison=m1+' minus '+m0),metric,values[m1][metric]-values[m0][metric]))
 print(co,'complete',flush=True)
vf=dump(out,'locked_external');dump(cal,'locked_slopes');u=dump(diff,'locked_contrasts')
print(u.query('metric=="C" and comparison in ["L_M minus L","MLI minus L","LYM minus Classes"]').round(4).to_string(index=False))

