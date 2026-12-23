from common import *
from lifelines import CoxTimeVaryingFitter,CoxPHFitter
exec((R/'code/meta.py').read_text(encoding='utf-8-sig').split('def study')[0])
# Absolute interval-specific HRs with shared nuisance effects, with and without changing M.
ans=[];sm=[];tm=365.25*3
for co in F:
 d=data(co,'OS');d.index.name='id'
 if d[d.OS_time>tm].OS.sum()>=10:
  for changing in [['L'],['L','M']]:
   a=d[C+['L','M','OS','OS_time']].copy().reset_index()
   b=a[a.OS_time>tm].copy();b['start']=tm;a['start']=0
   a.loc[a.OS_time>tm,'OS']=0;a.OS_time=a.OS_time.clip(upper=tm)
   for x in changing:a[x+'_after']=0.;b[x+'_after']=b[x]
   mod=CoxTimeVaryingFitter().fit(pd.concat([a,b],ignore_index=True),id_col='id',event_col='OS',start_col='start',stop_col='OS_time')
   for x in changing:
    p=mod.params_;v=mod.variance_matrix_.to_numpy()
    w=np.array([int(n in [x,x+'_after']) for n in p.index]);late=w@p.to_numpy();se=(w@v@w)**.5
    u=mod.summary.loc[x];r=mod.summary.loc[x+'_after']
    ans.append(dict(cohort=co,model='L_M',changing='_'.join(changing),term=x,early_events=int(a.OS.sum()),late_events=int(b.OS.sum()),early=u['exp(coef)'],early_lo=u['exp(coef) lower 95%'],early_hi=u['exp(coef) upper 95%'],late=np.exp(late),late_lo=np.exp(late-1.959964*se),late_hi=np.exp(late+1.959964*se),interaction_HR=r['exp(coef)'],p=r.p))
 if co=='GSE76427':
  for k in [0,.001,.01,.1]:
   for terms in [['L'],['M'],['MLI'],['L','M']]:
    for cov in [C,['age_10y','female']]:
     md=CoxPHFitter(penalizer=k).fit(d[cov+terms+['OS_time','OS']],'OS_time','OS')
     for z0 in terms:
      rr=md.summary.loc[z0];sm.append(dict(cohort=co,penalty=k,stage_adjusted='stage_II' in cov,model='_'.join(terms),marker=z0,HR=rr['exp(coef)'],lo=rr['exp(coef) lower 95%'],hi=rr['exp(coef) upper 95%']))
print(save(adj(pd.DataFrame(ans)),'joint_time').round(3).to_string(index=False));save(sm,'low_events_OS')
# Rebuild Table 2 quantitative components and do not edit the actual Word table.
s=pd.concat([sheet(4,1).assign(cohort='TCGA'),sheet(5,1)])
s=s[(s.model=='multivariable_stage_age_sex')&(s.term==s.main_variable)&s.cohort.isin(F)&s.term.isin(['L','M','MLI','TAM_module_z','LYM_module_z','total_immune_z'])].copy()
s=s[s.apply(lambda r:r.endpoint in ('OS',E[r.cohort]),axis=1)]
s=s.rename(columns={'CI_lower':'lo','CI_upper':'hi'})
assert len(s)==48
s['outcome']=np.where(s.endpoint=='OS','OS','mixed')
s=adj(s.reset_index(drop=True),'p','q_6_within_cohort',['cohort','outcome'])
save(s[['cohort','endpoint','term','n','events','HR','lo','hi','p','q_6_within_cohort']],'cohort_HRs_6')
pooled=[]
for (e,v),g in s.groupby(['outcome','term']):
 for label,l in [('four',F),('external',F[1:])]:
  pooled.append(dict(outcome=e,term=v,population=label,**pool(g[g.cohort.isin(l)])))
save(pooled,'six_scores_meta')
print('done')

