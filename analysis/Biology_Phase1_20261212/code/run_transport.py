"""TCGA OS coefficients and baseline frozen before evaluation in other cohorts."""
from pathlib import Path
import os
for k in ['OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS']:os.environ[k]='1'
import json,warnings
import numpy as np
import pandas as pd
from lifelines import CoxPHFitter,KaplanMeierFitter
from cox_engine import fit,cindex,baseline,survival_at

OUT=Path(__file__).resolve().parents[1]
CLIN=['stage_II','stage_III_IV','age_10y','female']
MODELS={'base':CLIN,'M':CLIN+['M'],'Classes':CLIN+['Immune-high','Lymphoid-dominant','Myeloid-dominant'],'L':CLIN+['L'],'MLI':CLIN+['MLI'],'L_M':CLIN+['L','M']}

def km_risk(t,e,tm):
 s=1.
 for v in np.unique(t[(t<=tm)&(e==1)]):s*=1.-np.sum((t==v)&(e==1))/np.sum(t>=v)
 return 1-s

def censor_weights(t,e,tm):
 # Reverse Kaplan-Meier: deaths at a tied time leave risk set before censoring.
 times=np.unique(t);surv=[];s=1.
 for v in times:
  death=np.sum((t==v)&(e==1));cens=np.sum((t==v)&(e==0));risk=np.sum(t>=v)-death
  if risk>0:s*=1-cens/risk
  surv.append(s)
 surv=np.asarray(surv)
 # Right-continuous convention matched to scikit-survival IPCW implementation.
 ii=np.searchsorted(times,t,side='right')-1
 ge=np.where(ii<0,1.,surv[np.maximum(ii,0)])
 k=np.searchsorted(times,tm,side='right')-1;gt=1. if k<0 else surv[k]
 return ge,gt

def time_metrics(t,e,r,surv,tm):
 case=(t<=tm)&(e==1);ctrl=t>tm;ge,gt=censor_weights(t,e,tm)
 if not case.any() or not ctrl.any() or gt<=0 or np.any(ge[case]<=0):return np.nan,np.nan
 w=1/ge[case];diff=r[case,None]-r[ctrl][None,:]
 auc=np.sum(w[:,None]*((diff>1e-8)+.5*(np.abs(diff)<=1e-8)))/(w.sum()*ctrl.sum())
 bs=(np.sum(surv[case]**2/ge[case])+np.sum((1-surv[ctrl])**2/gt))/len(t)
 return auc,bs

def prep(c):
 d=pd.read_csv(OUT/'inputs'/f'{c}_analysis.csv',index_col=0)
 d=d.join(pd.get_dummies(d.immune_class,dtype=float))
 return d.loc[d.OS_time.gt(0)&d.OS.isin([0,1]),CLIN+['L','M','MLI','OS','OS_time']+['Immune-high','Lymphoid-dominant','Myeloid-dominant']].dropna()

def main():
 dest=OUT/'results/transport';dest.mkdir(parents=True,exist_ok=True)
 train=prep('TCGA');tt=train.OS_time.to_numpy();te=train.OS.to_numpy();models={};coef=[]
 for name,cols in MODELS.items():
  x=train[cols].to_numpy();b,center,status=fit(x,tt,te);assert status==0
  bt,bh=baseline(x,tt,te,b,center);models[name]=(cols,b,center,bt,bh)
  for c,v in zip(cols,b):coef.append({'model':name,'term':c,'coef':v,'center':center,'train_n':len(train),'train_events':int(te.sum()),'ridge_alpha':1})
  pd.DataFrame({'time_days':bt,'baseline_cumulative_hazard':bh}).to_csv(dest/f'TCGA_{name}_baseline.csv',index=False)
 pd.DataFrame(coef).to_csv(dest/'frozen_TCGA_coefficients.csv',index=False)
 perf=[];deltas=[];timed=[];cal=[];support=[];errors=[]
 for ci,cohort in enumerate(['GSE14520','GSE76427','CHCC-HBV','LIRI-JP']):
  d=prep(cohort);t=d.OS_time.to_numpy(float);e=d.OS.to_numpy(float);n=len(d)
  meta={'cohort':cohort,'endpoint':'OS','n':n,'events':int(e.sum())}
  risks={};survs={};point={};bootc={k:[] for k in models};boott={}
  for year in [1,3]:
   tm=365.25*year;ge,gt=censor_weights(t,e,tm)
   ok=int((t>tm).sum())>=10 and int(((t<=tm)&(e==1)).sum())>=10 and gt>.1
   support.append({**meta,'year':year,'time_days':tm,'at_risk_after_time':int((t>tm).sum()),'events_by_time':int(((t<=tm)&(e==1)).sum()),'G_time':gt,'supported':ok})
   for name in models:boott[(name,year)]=[]
  for name,(cols,b,center,bt,bh) in models.items():
   x=d[cols].to_numpy();r=x@b-center;risks[name]=r
   point[name]=cindex(t,e,r)
   slope=low=high=np.nan
   with warnings.catch_warnings(record=True) as ww:
    warnings.simplefilter('always')
    try:
     f=CoxPHFitter().fit(pd.DataFrame({'t':t,'e':e,'lp':r}),'t','e');q=f.summary.loc['lp'];slope=q['coef'];low=q['coef lower 95%'];high=q['coef upper 95%']
    except Exception as ex:errors.append({**meta,'model':name,'stage':'calibration_slope','error':str(ex)})
    for w in ww:errors.append({**meta,'model':name,'stage':'calibration_warning','error':str(w.message)})
   perf.append({**meta,'model':name,'C':point[name],'calibration_slope':slope,'slope_CI_low':low,'slope_CI_high':high,'slope_ideal':1})
   for year in [1,3]:
    tm=365.25*year;s=survival_at(x,b,center,bt,bh,tm);survs[(name,year)]=s
    sup=next(v for v in support if v['cohort']==cohort and v['year']==year)
    if not sup['supported']:continue
    auc,bs=time_metrics(t,e,r,s,tm)
    timed.append({**meta,'model':name,'year':year,'AUC':auc,'Brier':bs,'mean_predicted_risk':float((1-s).mean()),'KM_observed_risk':km_risk(t,e,tm)})
    groups=pd.qcut(pd.Series(r),3,labels=False,duplicates='drop').to_numpy()
    for group in np.unique(groups):
     ix=groups==group;k=KaplanMeierFitter().fit(t[ix],e[ix]);sf=float(k.predict(tm));cl=k.confidence_interval_survival_function_;ixc=np.searchsorted(cl.index,tm,side='right')-1
     lo,hi=(1.-cl.iloc[ixc,1],1.-cl.iloc[ixc,0]) if ixc>=0 else (0.,0.)
     cal.append({**meta,'model':name,'year':year,'risk_tertile':int(group)+1,'group_n':int(ix.sum()),'group_events_by_time':int(((t[ix]<=tm)&(e[ix]==1)).sum()),'group_at_risk':int((t[ix]>tm).sum()),'predicted_risk':float((1-s[ix]).mean()),'observed_risk':1-sf,'observed_low':lo,'observed_high':hi})
  rng=np.random.default_rng(202610280+ci)
  for rep in range(1000):
   ix=rng.integers(n,size=n);tb=t[ix];eb=e[ix]
   for name in models:
    bootc[name].append(cindex(tb,eb,risks[name][ix]))
    for year in [1,3]:
     if not next(v for v in support if v['cohort']==cohort and v['year']==year)['supported']:continue
     auc,bs=time_metrics(tb,eb,risks[name][ix],survs[(name,year)][ix],365.25*year)
     boott[(name,year)].append([auc,bs,km_risk(tb,eb,365.25*year),np.mean(1-survs[(name,year)][ix])])
   if (rep+1)%250==0:print(cohort,'transport bootstrap',rep+1,flush=True)
  for row in perf:
   if row['cohort']!=cohort:continue
   row['C_CI_low'],row['C_CI_high']=np.nanquantile(bootc[row['model']],[.025,.975])
  for a,b in [('L','base'),('MLI','base'),('L_M','base'),('MLI','L'),('L_M','L'),('M','base'),('Classes','base'),('Classes','L'),('Classes','L_M'),('Classes','MLI'),('L_M','M')]:
   dist=np.asarray(bootc[a])-bootc[b];lo,hi=np.nanquantile(dist,[.025,.975])
   deltas.append({**meta,'comparison':a+' minus '+b,'delta_C':point[a]-point[b],'CI_low':lo,'CI_high':hi,'CI_scope':'target patient bootstrap; frozen training model and cohort scores'})
  for row in timed:
   if row['cohort']!=cohort:continue
   arr=np.asarray(boott[(row['model'],row['year'])]);basearr=np.asarray(boott[('base',row['year'])])
   for j,col in enumerate(['AUC','Brier','KM_observed_risk','mean_predicted_risk']):row[col+'_low'],row[col+'_high']=np.nanquantile(arr[:,j],[.025,.975])
   basept=next(v for v in timed if v['cohort']==cohort and v['model']=='base' and v['year']==row['year'])
   for j,col in enumerate(['AUC','Brier']):
    row['delta_'+col+'_vs_base']=row[col]-basept[col]
    row['delta_'+col+'_low'],row['delta_'+col+'_high']=np.nanquantile(arr[:,j]-basearr[:,j],[.025,.975])
  pred=pd.DataFrame({'patient_id':d.index,'OS_time':t,'OS':e,**{k+'_LP':v for k,v in risks.items()},**{f'{k}_{yr}y_risk':1-v for (k,yr),v in survs.items()}})
  pred.to_csv(dest/(cohort+'_predictions.csv'),index=False)
  for fn,rows in [('performance',perf),('comparisons',deltas),('time_performance',timed),('calibration_groups',cal),('time_support',support),('failures',errors)]:pd.DataFrame(rows).to_csv(dest/(fn+'.csv'),index=False)
  np.savez_compressed(dest/(cohort+'_bootstrap.npz'),**{k:np.asarray(v) for k,v in bootc.items()})
 print(pd.DataFrame(perf).to_string(index=False),flush=True)
 (dest/'complete.json').write_text(json.dumps({'target_bootstrap':1000,'training':'TCGA OS','targets':4,'calibration_model_updated':False}))
if __name__=='__main__':main()
