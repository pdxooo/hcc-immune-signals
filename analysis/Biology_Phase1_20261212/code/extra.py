from common import *
from lifelines import CoxPHFitter
from lifelines.statistics import proportional_hazard_test
# Import only the estimation routine to avoid regenerating previous files.
exec((R/'code/meta.py').read_text(encoding='utf-8-sig').split('def study')[0])
summary=[];res=[];ph=[]
for c in F+['LIRI-JP']:
 d0=data(c,'OS')
 for t in [2,3,4,0]:
  d=d0.copy()
  if t:
   d.loc[d.OS_time>365.25*t,'OS']=0;d.OS_time=d.OS_time.clip(upper=t*365.25)
  for model,ss in [('L',['L']),('M',['M']),('MLI',['MLI']),('L_M',['L','M'])]:
   ds=d[C+ss+['OS_time','OS']]
   mod=CoxPHFitter().fit(ds,'OS_time','OS')
   for marker in ss:
    rr=mod.summary.loc[marker];res.append(dict(cohort=c,n=len(ds),deaths=int(ds.OS.sum()),years=t or 'full',model=model,marker=marker,HR=rr['exp(coef)'],lo=rr['exp(coef) lower 95%'],hi=rr['exp(coef) upper 95%'],p=rr.p))
    if t==0 and model=='L_M':
     ph.append(dict(cohort=c,marker=marker,p=proportional_hazard_test(mod,ds,time_transform='rank').summary.loc[marker,'p']))
from scipy.stats import t
h=save(res,'horizon_HRs')
save(adj(pd.DataFrame(ph)),'joint_PH')
for (years,model,marker),g in h.groupby(['years','model','marker']):
 for nm,lst in [('four',F),('external',F[1:]),('five',F+['LIRI-JP'])]:
  summary.append(dict(years=years,model=model,marker=marker,population=nm,**pool(g[g.cohort.isin(lst)])))
m=save(summary,'horizon_meta');print(m[(m.marker=='L')&(m.population=='four')][['years','model','REML_HR','HK_lo','HK_hi','mHK_lo','mHK_hi']].round(4))
print(pd.DataFrame(ph))


