from common import *
from scipy.optimize import minimize_scalar,brentq
from scipy.stats import norm,t,chi2
def pool(g):
 y=np.log(g.HR.to_numpy());v=((np.log(g.hi.to_numpy())-np.log(g.lo.to_numpy()))/(2*norm.ppf(.975)))**2;k=len(y)
 assert k>=2 and np.all(np.isfinite(v)) and min(v)>0 and g.cohort.is_unique
 def fit(tau):
  w=1/(v+tau);mu=np.average(y,weights=w);q=sum(w*(y-mu)**2);obj=sum(np.log(v+tau))+np.log(sum(w))+q;return w,mu,q,obj
 def fun(h):
  w,m,_,_=fit(h);return np.sum(w**2*(y-m)**2)-np.sum(w)+np.sum(w*w)/np.sum(w)
 opt=minimize_scalar(lambda x:fit(x)[3],bounds=(0,5),method='bounded',options={'xatol':1e-12});tau=opt.x if opt.fun<fit(0)[3]-1e-10 else 0
 independent=brentq(fun,0,5) if fun(0)>0 else 0
 w,m,q,_=fit(tau); f=q/(k-1);se=np.sqrt(1/sum(w));tv=t.ppf(.975,k-1)
 w0,m0,q0,_=fit(0);td=max(0,(q0-(k-1))/(sum(w0)-sum(w0*w0)/sum(w0)));wd,md,_,_=fit(td);a=norm.ppf(.975)/np.sqrt(wd.sum())
 return dict(k=k,DL_HR=np.exp(md),DL_lo=np.exp(md-a),DL_hi=np.exp(md+a),REML_HR=np.exp(m),HK_lo=np.exp(m-tv*se*np.sqrt(f)),HK_hi=np.exp(m+tv*se*np.sqrt(f)),mHK_lo=np.exp(m-tv*se*np.sqrt(max(1,f))),mHK_hi=np.exp(m+tv*se*np.sqrt(max(1,f))),tau2_REML=tau,I2=100*max(0,1-(k-1)/q0) if q0 else 0,DL_p=2*norm.sf(abs(md)*np.sqrt(wd.sum())),REML_check_error=abs(tau-independent),cohorts='/'.join(g.cohort))
def study(tb,label,marker='marker',ep='endpoint'):
 for (e,v),g in tb.groupby([ep,marker]):
  if len(g)>1:summary.append(dict(set=label,outcome=e,score=v,**pool(g)))
def get(name):return pd.read_csv(A/(name+'.csv'))
def groups(df):
 df=df.copy();df['outcome']=np.where(df.endpoint=='OS','OS','mixed');return df
summary=[]
hr=groups(get('hazards'));h=hr[hr.cohort.isin(F)]
study(h,'original',ep='outcome');study(h[h.cohort!='TCGA'],'external_only',ep='outcome');study(hr[hr.endpoint=='OS'],'five_OS')
for leave in F:study(h[h.cohort!=leave],'without_'+leave,ep='outcome')
study(h[h.cohort.isin(['GSE14520','CHCC-HBV'])&h.endpoint.eq('REC')],'REC_input')
study(get('windows').query('window=="early" and endpoint=="OS" and cohort!="LIRI-JP"'),'0_3y')
study(get('windows').query('window=="late" and endpoint=="OS" and events>=10'),'3y_landmark')
sc=groups(get('scoring_sensitivity'));study(sc,'method_sensitivity','score','outcome')
end=get('endpoint_models');end=end[(end.term==end.score)&end.endpoint.eq('REC')]
for scenario,g in end.groupby('scenario'):study(g,'REC_'+scenario,'term')
inc=get('core/associations');inc=groups(inc[(inc.model=='L_M')&inc.term.isin(['L','M'])].rename(columns={'CI_low':'lo','CI_high':'hi'}))
study(inc[inc.cohort.isin(F)],'joint_L_M','term','outcome');study(inc[inc.cohort.isin(F[1:])],'joint_external','term','outcome')
study(groups(get('module_survival')),'TAM_grid','id','outcome')
cl=get('clinical');study(groups(cl[(cl.term==cl.score)&cl.scenario.eq('AFP_cirrhosis')]),'AFP_cirrhosis_two','term','outcome')
study(groups(cl[(cl.term==cl.score)&cl.scenario.eq('BCLC_instead_stage')]),'BCLC_three','term','outcome')
meta=save(summary,'meta');print(meta.query('score in ["L","L_shared5","L_ss","MLI","M"] and set in ["original","0_3y","joint_L_M","REC_events_strictly_before_OS_time","method_sensitivity","joint_external","external_only","REC_recurrence_or_death"]')[['set','outcome','score','DL_HR','REML_HR','HK_lo','HK_hi','mHK_lo','mHK_hi','I2']].round(3).to_string(index=False))
print('REML error',meta.REML_check_error.max());assert meta.REML_check_error.max()<1e-5
s=sheet(5,3);s=s[s.model=='multivariable_stage_age_sex']
for row in meta[meta.set=='original'].itertuples():
 q=s[(s.family==('OS' if row.outcome=='OS' else 'progression_recurrence'))&(s.variable==row.score)].iloc[0]
 assert abs(q.RE_HR-row.DL_HR)<1e-5 and abs(q.RE_CI_lower-row.DL_lo)<1e-5 and abs(q.RE_CI_upper-row.DL_hi)<1e-5

