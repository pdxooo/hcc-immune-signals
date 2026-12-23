from common import *
from lifelines import CoxTimeVaryingFitter
rng=np.random.default_rng(202612123)
# Use equal total UMI per paired state in the same sample, without replacement.
ans=[];repeat=500
for at in ['GSE149614','GSE151530']:
 d=pd.read_csv(R/'inputs'/(at+'_raw_aggregate.csv'));d=d.loc[d.cells>=5]
 gs=sorted(set(tam)-ann)
 for st in ['C1Q+ TAM','SPP1+ TAM']+(['Kupffer-like'] if at=='GSE149614' else []):
  delta={};minimum=[]
  for (p,s),g in d.groupby(['patient_id','sample_id']):
   g=g.set_index('myeloid_state')
   if st not in g.index or 'FCN1+ monocyte' not in g.index:continue
   g=g.loc[[st,'FCN1+ monocyte']];depth=int(g.UMI.min());vs=[]
   minimum.append(depth)
   for _,b in g.iterrows():
    counts=b[gs].to_numpy(dtype='int64');cnts=np.append(counts,int(b.UMI-counts.sum()))
    mat=rng.multivariate_hypergeometric(cnts,depth,size=repeat,method='marginals')
    vs.append(np.mean(np.log2(1+mat[:,:-1]*(1e6/depth)),axis=1))
   delta.setdefault(p,[]).append(vs[0]-vs[1])
  a=np.array([np.mean(v,axis=0) for v in delta.values()]);v=a.mean(axis=1)
  ans.append(dict(atlas=at,state=st,patients=len(v),pairs=len(minimum),median_depth=np.median(minimum),draws=repeat,higher=sum(v>0),median_delta=np.median(v),median_positive_draw_fraction=np.mean(np.median(a,axis=0)>0),p=stats.wilcoxon(v,method='exact').pvalue))
print(save(adj(pd.DataFrame(ans)),'cell_depth').round(4).to_string(index=False))
# Recover both interval estimates and CIs conditional on common covariate effects for time varying association.
tt=[];h=365.25*3
for row in pd.read_csv(A/'interaction.csv').itertuples():
 co,ep,v=row.cohort,row.endpoint,row.marker;t=ep+'_time';d=data(co,ep);d.index.name='id';early=d.copy()
 early.loc[early[t]>h,ep]=0;early[t]=np.minimum(early[t],h)
 a=early[C+[v,t,ep]].copy().reset_index();a['start']=0.;a['late']=0.
 b=d.loc[d[t]>h,C+[v,t,ep]].copy().reset_index();b['start']=h;b['late']=b[v];b[v]=0.
 df=pd.concat([a,b],ignore_index=True)
 mod=CoxTimeVaryingFitter().fit(df,id_col='id',event_col=ep,start_col='start',stop_col=t)
 for term,n,ev,hr in [(v,len(a),a[ep].sum(),row.early_HR),('late',len(b),b[ep].sum(),row.late_HR)]:
  z0=mod.summary.loc[term]
  assert np.isclose(z0['exp(coef)'],hr,rtol=1e-5)
  tt.append(dict(cohort=co,endpoint=ep,marker=v,period='early' if term==v else 'late',n=n,events=int(ev),HR=hr,lo=z0['exp(coef) lower 95%'],hi=z0['exp(coef) upper 95%'],interaction_p=row.p,interaction_q=row.q))
save(tt,'time_varying_CIs')
# Re-check response contrasts on existing patient-score matrices only. No re-fitting or pooling.
prior=R.parent/'pretreatment_ici_application_20261107/results';other=R.parent/'public_ici_axes_20261107/results'
ici=[]
def au(d,x,tag,label,context,vf):
 for s in ['L','M','MLI']:
  assert d[s].notna().all() and not d[s].duplicated().any()
  yes,no=d.loc[x,s],d.loc[~x,s];test=stats.mannwhitneyu(yes,no,method='exact',alternative='two-sided')
  old=vf[vf.score==s].iloc[0];auc=test.statistic/len(yes)/len(no)
  assert abs(auc-old.auc_higher_score)<1e-8
  ici.append(dict(cohort=tag,endpoint=label,timing=context,score=s,n=len(d),responders=len(yes),auc=auc,prior_lo=old.auc_CI_low,prior_hi=old.auc_CI_high,p=test.pvalue))
d=pd.read_csv(prior/'GSE302495_patient_scores_and_outcomes.csv')
assert d.patient_id.is_unique and d.stage.eq('pre-treatment').all()
for lab in ['RECIST_response','study_response']:
 au(d,d[lab]==1,'GSE302495',lab,'pre',pd.read_csv(prior/'GSE302495_response_results.csv').query('endpoint==@lab'))
d=pd.read_csv(prior/'GSE215011_reused_patient_scores.csv')
assert d.patient.is_unique
au(d,d.response.eq('R'),'GSE215011','author_mRECIST_response','pre',pd.read_csv(prior/'GSE215011_full_axes_response_results.csv'))
priorres=pd.read_csv(other/'response_associations_all9.csv').rename(columns={'auc_higher_in_R':'auc_higher_score','auc_ci_low':'auc_CI_low','auc_ci_high':'auc_CI_high'})
for tag,d in pd.read_csv(other/'all_patient_scores.csv').groupby('cohort'):
 assert d.patient.is_unique
 au(d,d.response.eq('R'),tag,'annotated_response','post' if tag=='GSE235863' else 'unclear',priorres[priorres.cohort==tag])
df=save(adj(pd.DataFrame(ici)),'prior_ICI_audit')
print(df.query('score=="L"').round(4).to_string(index=False))
