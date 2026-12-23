from common import *
from lifelines import CoxPHFitter,CoxTimeVaryingFitter,KaplanMeierFitter
from lifelines.statistics import proportional_hazard_test
from lifelines.utils import restricted_mean_survival_time
import warnings
h=365.25*3
flow=[];roc=[];windows=[];checks=[];restr=[];inter=[];censors=[];issues=[]
rng=np.random.default_rng(202612120)
def rmst(tt,ee,h):
 ix=np.argsort(tt);tt=tt[ix];ee=ee[ix];times,ind=np.unique(tt,return_index=True);risk=len(tt)-ind;deaths=np.add.reduceat(ee,ind);k=times<=h
 if max(tt)<h and np.prod(1-deaths/risk)>1e-10:return np.nan
 return np.sum(np.diff(np.r_[0,times[k],h])*np.r_[1,np.cumprod(1-deaths[k]/risk[k])])
def rowfit(d,t,e,v):
 model=CoxPHFitter().fit(d[[t,e,v]+C],t,e);r=model.summary.loc[v];return model,dict(HR=r['exp(coef)'],lo=r['exp(coef) lower 95%'],hi=r['exp(coef) upper 95%'],p=r.p)
ss=sheet(5,4)
for co in F+['LIRI-JP']:
 for ep in (['OS',E[co]] if co in E else ['OS']):
  t=ep+'_time';src=inp(co);valid=src[src[t].gt(0)&src[ep].isin([0,1])];d=data(co,ep);d.index.name='id'
  early=d.copy();early.loc[early[t]>h,ep]=0;early[t]=np.minimum(early[t],h)
  late=d[d[t]>h].copy();late[t]-=h
  meta=dict(cohort=co,endpoint=ep);km=KaplanMeierFitter().fit(d[t],1-d[ep])
  flow.append(dict(**meta,input=len(src),valid_endpoint=len(valid),excluded_for_covariates=len(valid)-len(d),stage_missing_valid=valid.stage_group.isna().sum(),age_missing_valid=valid.age.isna().sum(),sex_missing_valid=valid.sex.isna().sum(),n=len(d),events=int(d[ep].sum()),early=int(early[ep].sum()),after3y=len(late),late=int(late[ep].sum()),censored_by3y=int(sum((d[t]<=h)&d[ep].eq(0))),censor_surv3=km.predict(h),reverse_KM_year=km.median_survival_time_/365.25))
  for v in ['L','M','MLI']:
   dat=dict(**meta,marker=v)
   main,orig=rowfit(d,t,ep,v)
   ph=proportional_hazard_test(main,d[[t,ep,v]+C],time_transform='rank').summary.loc[v,'p']
   logph=proportional_hazard_test(main,d[[t,ep,v]+C],time_transform='log').summary.loc[v,'p']
   roc.append(dict(**dat,n=len(d),events=int(d[ep].sum()),**orig,rank_PH_p=ph,log_PH_p=logph))
   cen=d.copy();cen[ep]=1-cen[ep];_,cc=rowfit(cen,t,ep,v);censors.append(dict(**dat,**cc))
   for label,sub in [('early',early),('late',late)]:
    nr=int(sub[ep].sum());info=dict(**dat,window=label,n=len(sub),events=nr)
    if nr<10:
     windows.append(dict(**info,note='<10 events'));continue
    try:
     with warnings.catch_warnings(record=True) as ww:
      warnings.simplefilter('always');_,res=rowfit(sub,t,ep,v)
     for w in ww:issues.append(dict(**info,note=str(w.message)))
     windows.append(dict(**info,**res,note='sparse fit warning' if ww else ''))
     sub0=ss[(ss.cohort==co)&(ss.endpoint==ep)&(ss.term==v)&(ss.model=='multivariable_stage_age_sex')&ss.window.str.startswith('0' if label=='early' else 'landmark')]
     if len(sub0) and sub0.HR.notna().all():checks.append(dict(**info,diff=abs(sub0.HR.iloc[0]-res['HR'])))
    except Exception as err:issues.append(dict(**info,note=str(err)));windows.append(dict(**info,note='fit failed'))
   if late[ep].sum()>=10 and early[ep].sum()>=10:
    a=early[C+[v,t,ep]].copy().reset_index();a['start']=0.;a['after']=0.
    b=d.loc[d[t]>h,C+[v,t,ep]].copy().reset_index();b['start']=h;b['after']=b[v]
    df=pd.concat([a,b],ignore_index=True)
    mod=CoxTimeVaryingFitter().fit(df,id_col='id',event_col=ep,start_col='start',stop_col=t)
    g=mod.summary.loc['after'];inter.append(dict(**dat,early_HR=np.exp(mod.params_[v]),late_HR=np.exp(mod.params_[v]+mod.params_.after),ratio=g['exp(coef)'],lo=g['exp(coef) lower 95%'],hi=g['exp(coef) upper 95%'],p=g.p))
  for v in ['L','MLI','classes']:
   if v=='classes':groups=[valid[valid.immune_class.eq(g)] for g in ['Myeloid-dominant','Lymphoid-dominant']]
   else:groups=[valid[valid[v]>=src[v].median()],valid[valid[v]<src[v].median()]]
   for horizon in [h,2*365.25]:
    pts=[];bs=[]
    for sub in groups:
     ts=sub[t].to_numpy();es=sub[ep].to_numpy();pt=rmst(ts,es,horizon)
     if np.isfinite(pt):assert abs(pt-restricted_mean_survival_time(KaplanMeierFitter().fit(ts,es),t=horizon))<1e-5
     pts.append(pt);bs.append([rmst(ts[ix],es[ix],horizon) for ix in rng.integers(0,len(ts),size=(1000,len(ts)))])
    diff=(np.array(bs[0])-np.array(bs[1]))/30.4375;lo,hi=np.nanquantile(diff,[.025,.975])
    if np.isfinite(diff).sum()<900 or not np.isfinite(pts).all():lo=hi=np.nan
    restr.append(dict(**meta,horizon_years=horizon/365.25,contrast=v,at_risk_1=int(sum(groups[0][t]>=horizon)),at_risk_0=int(sum(groups[1][t]>=horizon)),n1=len(groups[0]),n0=len(groups[1]),difference_months=(pts[0]-pts[1])/30.4375,lo=lo,hi=hi,valid_boot=np.isfinite(diff).sum()))
 print('done',co,flush=True)
save(flow,'flow');save(windows,'windows');save(adj(pd.DataFrame(inter)),'interaction');save(adj(pd.DataFrame(censors)),'censoring');save(restr,'RMST');save(checks,'window_comparison');save(issues,'time_warnings')
df=pd.DataFrame(roc);df['family']=np.where(df.cohort=='LIRI-JP','sensitivity','main');save(adj(df,'rank_PH_p','PH_q','family'),'hazards')
print(pd.DataFrame(inter).round(4).to_string(index=False));print('max HR discrepancy',pd.DataFrame(checks)['diff'].max())
