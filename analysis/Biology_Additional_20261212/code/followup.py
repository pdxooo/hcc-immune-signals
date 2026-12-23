from base import *
from lifelines import CoxTimeVaryingFitter,KaplanMeierFitter
from cox_engine import fit_cox
import warnings
rng=np.random.default_rng(2931226);h=3*365.25
log=[];est=[];leg=[];res=[];diagnostics=[]
# At each unique death time include the risk set immediately before the event. Efron partial likelihood.
def riskrows(d):
 t=d.OS_time.to_numpy();e=d.OS.to_numpy();times=np.unique(t[e==1]);i,j=np.where(t[:,None]>=times)
 ids=np.arange(len(d));start=np.r_[0,times[:-1]]
 q=d.iloc[i][C+['L','M','MLI']].copy().reset_index(drop=True);q['id']=ids[i];q['start']=start[j];q['stop']=times[j];q['event']=((t[i]==times[j])&(e[i]==1)).astype(int)
 assert q.event.sum()==e.sum()
 return q
def censor_adjust(d,co):
 # Three-year status weighted by probability of remaining uncensored, from a cohort-specific conditional censoring model.
 # Death on a tied day comes before censoring. Observed deaths get 1/G(T-), survivors through horizon 1/G(h).
 T=d.OS_time.to_numpy();dead=d.OS.to_numpy();x=np.ascontiguousarray(d[C+['L','M']].to_numpy(float));n=len(T)
 e=((T<=h)&(dead==0)).astype(float);tt=np.minimum(T,h)
 ids=np.argsort(-tt,kind='stable');xs=np.ascontiguousarray(x[ids])
 cut=np.unique(tt[e==1]);before=(tt[:,None]>=cut[None,:]);current=(tt[:,None]==cut[None,:])&(e[:,None]==1)
 before&=~((tt[:,None]==cut[None,:])&((dead==1)&(T<=h))[:,None])
 assert (np.sum(current,axis=0)>0).all()
 groups={(v,k):(d[v].to_numpy()>=inp(co)[v].median())==k for v in ['L','MLI'] for k in [False,True]}
 result={};wa=[]
 # For the censoring hazard, move tied deaths just before censoring.
 tm=tt.copy();tm[(dead==1)&(T<=h)]=np.nextafter(tm[(dead==1)&(T<=h)],-np.inf)
 ids=np.argsort(-tm,kind='stable');xs=np.ascontiguousarray(x[ids])
 for k in range(501):
  w=np.ones(n) if not k else rng.multinomial(n,np.ones(n)/n).astype(float)
  beta,ctr,ok=fit_cox(xs,tm[ids],e[ids],w[ids],1.)
  if ok:raise RuntimeError('censor fit')
  rate=np.exp(x@beta-ctr)
  risk=(w*rate)@before;counts=w@current;haz=np.divide(counts,risk,out=np.zeros(len(risk)),where=risk>0)
  H=np.cumsum(np.r_[0,haz]);i=np.searchsorted(cut,tt,side='left');i[T>h]=len(cut)
  known=((dead==1)&(T<=h))|(T>h)
  iw=np.exp(np.minimum(H[i]*rate,20))*known
  for mode in ['conditional','cap10']:
   weights=iw if mode=='conditional' else np.minimum(iw,10)
   if k==0:
    diagnostics.append(dict(cohort=co,mode=mode,n=n,censored_by3=int(e.sum()),observed=int(known.sum()),max_weight=weights.max(),p99=np.quantile(weights[known],.99),effective_n=weights.sum()**2/sum(weights**2)))
   for v in ['L','MLI']:
    vals=[]
    for high in [False,True]:
     use=groups[v,high]*weights*w
     vals.append(use@((T<=h)&(dead==1))/use.sum())
    result.setdefault((v,mode),[]).append([*vals,vals[1]-vals[0]])
 for (v,mode),rows in result.items():
  lo,hi=np.quantile(np.asarray(rows)[1:,2],[.025,.975])
  km=[]
  for flag in [False,True]:
   ix=groups[v,flag];km.append(1-KaplanMeierFitter().fit(T[ix],dead[ix]).predict(h))
  res.append(dict(cohort=co,score=v,method=mode,km_low=km[0],km_high=km[1],km_difference=km[1]-km[0],ipcw_low=rows[0][0],ipcw_high=rows[0][1],ipcw_difference=rows[0][2],lo=lo,hi=hi,repeats=500))
for c in F:
 d=data(c,'OS');r=riskrows(d)
 for v in ['L','M','MLI']:
  q=r[['id','start','stop','event']+C+[v]].copy()
  md=CoxTimeVaryingFitter().fit(q,id_col='id',start_col='start',stop_col='stop',event_col='event')
  before=prev('hazards').query('cohort==@c & endpoint=="OS" & marker==@v').iloc[0]
  assert abs(np.exp(md.params_[v])-before.HR)<1e-4
  q['score_logtime']=q[v]*np.log(q.stop/365.25)
  with warnings.catch_warnings(record=True) as warn:
   warnings.simplefilter('always')
   m=CoxTimeVaryingFitter().fit(q,id_col='id',start_col='start',stop_col='stop',event_col='event')
  assert not warn,[str(w.message) for w in warn]
  u=m.summary.loc['score_logtime'];log.append(dict(cohort=c,score=v,n=len(d),events=int(d.OS.sum()),HR_ratio_per_time_doubling=2**u.coef,lo=2**u['coef lower 95%'],hi=2**u['coef upper 95%'],p=u.p))
  for yr in [1.,3.]:
   ve=m.variance_matrix_.to_numpy();x=np.r_[np.zeros(len(C)),1,np.log(yr)]
   assert m.params_.index.tolist()==C+[v,'score_logtime']
   mu=x@m.params_;se=np.sqrt(x@ve@x)
   est.append(dict(cohort=c,score=v,year=yr,at_risk=sum(d.OS_time>=yr*365.25),HR=np.exp(mu),lo=np.exp(mu-1.959964*se),hi=np.exp(mu+1.959964*se)))
 censor_adjust(d,c)
 print(c,'complete',flush=True)
u=dump(adj(pd.DataFrame(log)),'continuous_time_test')
dump(est,'continuous_time_estimates')
dump(diagnostics,'ipcw_checks');ip=dump(res,'ipcw_3yr')
print(u.query('score=="L"').round(4).to_string(index=False));print(ip.query('method=="conditional"').round(3).to_string(index=False))
# Verify Figure 2 panel G values and limits against the original workbook.
s=sheet(5,4).query('endpoint=="OS" and term in ["L","MLI"] and model=="multivariable_stage_age_sex"').copy()
s['period']=np.where(s.window.str.startswith('0'),'early','late')
g=prev('windows').query('cohort in @F and marker in ["L","MLI"] and endpoint=="OS"').copy()
j=g.merge(s.rename(columns={'term':'marker','window':'prevwindow','HR':'prev_HR'}),left_on=['cohort','marker','window'],right_on=['cohort','marker','period'],how='left',suffixes=('','_old'))
assert j.shape[0]==16 and j.prev_HR.notna().sum()==12
for curr,old in [('lo','CI_lower'),('hi','CI_upper'),('HR','prev_HR')]:assert (j[curr]-j[old]).abs().max()<1e-4
dump(j[['cohort','endpoint','marker','window','n','events','HR','lo','hi','p','note','prev_HR','CI_lower','CI_upper']],'Figure2G_check')
