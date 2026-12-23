from base2 import *
from scipy.special import logit,expit
from lifelines import KaplanMeierFitter
from lifelines.statistics import proportional_hazard_test
from scipy.stats import t
b=2000;rng=np.random.default_rng(4726902)
co=get('TCGA_coefficients');base=get('TCGA_baselines')
def vec(row,v):
 a,h=np.nanquantile(v[1:],[.025,.975]);return dict(**row,estimate=v[0],lo=a,hi=h,valid=int(np.isfinite(v[1:]).sum()))
dec=[];inter=[];fl=[];ph=[];m=[];decs=[];rescale=[]
for c in F:
 d=score(c,data(c,'OS')).sort_values('OS_time');ti=d.OS_time.values;ev=d.OS.values;n=len(d)
 km=KaplanMeierFitter().fit(ti,1-ev);q=inp(c);s=q.MLI.std(ddof=0)
 assert np.max(abs(q.M-q.L-q.MLI))<1e-5
 orig=prev('cohort_HRs_6').query('cohort==@c and term=="MLI" and endpoint=="OS"').iloc[0];rescale.append(dict(cohort=c,n=n,sd=s,HR=orig.HR**s,lo=orig.lo**s,hi=orig.hi**s))
 for y in [1,3,5]:
  h=y*365.25;incl=q.OS_time.gt(0)&q.OS.isin([0,1]);dlate=ti[ti>h]/365.25
  fl.append(dict(cohort=c,years=y,expression=len(q),OS_usable=int(incl.sum()),stage_missing=int(q.loc[incl,'stage_group'].isna().sum()),n=n,deaths=int(sum(ev)),median_reverse_KM=km.median_survival_time_/365.25,known_by_horizon=int(sum((ti>=h)|(ev==1))),fraction_known=np.mean((ti>=h)|(ev==1)),G=float(km.predict(h)),at_risk_after=len(dlate),deaths_later=int(ev[ti>h].sum()),min_followup_years_since_baseline=dlate.min() if len(dlate) else None,max_followup_years_since_baseline=dlate.max() if len(dlate) else None))
 for ep in ['OS',E[c]]:
  a=data(c,ep)
  for key,xx in dict(L=['L'],M=['M'],MLI=['MLI'],joint=['L','M']).items():
   z0=a[C+xx+[ep+'_time',ep]]
   fit=CoxPHFitter().fit(z0,ep+'_time',ep)
   ph0=proportional_hazard_test(fit,z0,time_transform='rank').summary
   for term,r in ph0.iterrows():ph.append(dict(cohort=c,endpoint=ep,model=key,term=term,chi2=r.test_statistic,p=r.p))
 W=np.r_[np.ones((1,n)),rng.multinomial(n,np.ones(n)/n,size=b)]
 tm,idx,rev0=np.unique(ti,return_index=True,return_inverse=True)
 tot=np.add.reduceat(W,idx,axis=1);de=np.add.reduceat(W*ev,idx,axis=1);risk=np.cumsum(tot[:,::-1],axis=1)[:,::-1]
 kg=np.cumprod(1-np.divide(tot-de,risk-de,out=np.zeros_like(de),where=risk>de),axis=1)
 for y in [1,3]:
  h=y*365.25;j=np.searchsorted(tm,h,side='right')-1
  cases=(ti<=h)&(ev>0);controls=ti>h
  ww=np.divide(W,kg[:,rev0],out=np.zeros_like(W),where=kg[:,rev0]>0)*cases
  wc=np.divide(W,kg[:,j,None],out=np.zeros_like(W),where=kg[:,j,None]>0)*controls
  good=(kg[:,j]>0)&(ww.sum(1)>0)&(wc.sum(1)>0)
  pts=np.arange(5,51,5)/100
  pred={};nets={}
  for key,g in co.groupby('model'):
   eta=(d[g.term].values-g['mean'].values)@g.beta.values
   p=1-np.exp(-np.interp(h,base.day,base[key])*np.exp(eta));pred[key]=p
   info=dict(cohort=c,years=y,model=key,assessment='apparent' if c=='TCGA' else 'external')
   if c!='TCGA':
    prevb=get('locked_external').query('cohort==@c and model==@key and metric=="Brier_'+str(y)+'yr"').estimate.iloc[0]
    assert abs(prevb-((ww[0]@((1-p)**2)+wc[0]@(p**2))/n))<1e-7
   off=logit(p);a=np.zeros(b+1)
   for _ in range(15):
    f=expit(off[None,:]+a[:,None]);step=(ww.sum(1)-((ww+wc)*f).sum(1))/np.maximum(((ww+wc)*f*(1-f)).sum(1),1e-10)
    a+=step.clip(-2,2)
    if abs(step[good]).max()<1e-9:break
   inter.append(vec(info,np.where(good&(abs(step)<1e-6),a,np.nan)))
  pred['all']=np.ones(n);pred['none']=np.zeros(n)
  for model,v in pred.items():
   mask=(v[:,None]>=pts)*1.
   nb=(ww@mask-wc@mask*pts/(1-pts))/n;nb[~good]=np.nan;nets[model]=nb
   for k,pt in enumerate(pts):dec.append(vec(dict(cohort=c,years=y,model=model,threshold=pt),nb[:,k]))
  for k1,k0 in [('L_M','L'),('MLI','L'),('MLI','base'),('L','base'),('L_M','MLI')]:
   for k,pt in enumerate(pts):decs.append(vec(dict(cohort=c,years=y,contrast=k1+' vs '+k0,threshold=pt),nets[k1][:,k]-nets[k0][:,k]))
 print(c,'done',flush=True)
z1=write2(fl,'Followup');print(z1[z1.years==3].to_string(index=False))
write2(adj(pd.DataFrame(ph),by=['cohort','endpoint']),'PH')
print(write2(rescale,'MLI SD'));print(pool(pd.DataFrame(rescale)))
write2(inter,'Intercept');write2(dec,'Benefit');z2=write2(decs,'Benefit change');print(z2.query('years==3 and contrast=="L_M vs L" and threshold==0.3').round(4).to_string(index=False))
summary=prev('six_scores_meta').query("population=='four' and outcome=='OS'").copy()
assert len(summary)==6
summary['q6']=bh(summary.DL_p.values)
se=(np.log(summary.mHK_hi)-np.log(summary.mHK_lo))/(2*t.ppf(.975,3))
di=t.ppf(.975,2)*np.sqrt(summary.tau2_REML+se**2)
summary['PIlo']=summary.REML_HR*np.exp(-di);summary['PIhi']=summary.REML_HR*np.exp(di)
print(write2(summary,'OS summary')[['term','DL_HR','DL_p','q6','tau2_REML','PIlo','PIhi']].round(4).to_string(index=False))

