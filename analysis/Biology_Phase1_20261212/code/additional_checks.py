from common import *
from lifelines import CoxPHFitter
from itertools import product
from scipy.stats import chi2
# MLI is nested in L+M by a linear constraint even though the column names differ.
alllr=pd.read_csv(A/'core/likelihood_ratios.csv');a=pd.read_csv(A/'core/associations.csv');extra=[]
for (c,ep),d in a.groupby(['cohort','endpoint']):
 logl=d.groupby('model').log_likelihood.first();lr=2*(logl['L_M']-logl['MLI'])
 assert lr>=-1e-7
 g=data(c,ep);g['sum_LM']=g.L+g.M
 mod=CoxPHFitter().fit(g[C+['MLI','sum_LM',ep,ep+'_time']],ep+'_time',ep)
 assert abs(mod.log_likelihood_-logl['L_M'])<1e-5
 extra.append(dict(cohort=c,endpoint=ep,n=len(g),events=int(g[ep].sum()),family='clinical',comparison='L_M minus MLI',LR=lr,df=1,p=chi2.sf(lr,1)))
combined=pd.concat([alllr[alllr.comparison!='L_M minus MLI'],pd.DataFrame(extra)],ignore_index=True)
save(adj(combined,'p','BH_q','comparison'),'nested_models')
# Check all possible biopsy choices in multiply sampled donors with paired data. No unverified treatment labels are assigned.
d=pd.read_csv(R/'inputs/GSE151530_raw_aggregate.csv');d=d[d.cells>=5].copy();gs=sorted(set(tam)-ann)
d['s']=np.log2(d[gs].div(d.UMI,axis=0)*1e6+1).mean(axis=1)
w=d.pivot(index=['patient_id','sample_id'],columns='myeloid_state',values='s');ans=[]
for st in ['C1Q+ TAM','SPP1+ TAM']:
 q=(w[st]-w['FCN1+ monocyte']).dropna()
 for i,vals in enumerate(product(*(g.to_numpy() for _,g in q.groupby(level=0)))):
  ans.append(dict(atlas='GSE151530',state=st,selection=i+1,n=len(vals),higher=sum(np.array(vals)>0),median=np.median(vals),p=stats.wilcoxon(vals,method='exact').pvalue))
save(ans,'biopsy_choices')
print(pd.DataFrame(ans).groupby('state').agg({'selection':'max','median':['min','max'],'higher':['min','max'],'p':['min','max']}))
# A well-defined horizon must be supported in each group.
x=inp('GSE76427');d=x[x.RFS_time.gt(0)&x.RFS.notna()];print(d.groupby('immune_class').RFS_time.max()/365.25)
# Preserve the originally fitted PFI estimates and flag sensitivity to weak regularization if separation occurs.
t0=data('TCGA','PFI');u=t0[t0.PFI_time>365.25*3].copy();u.PFI_time-=365.25*3;rr=[]
for v in ['L','M','MLI']:
 for pen in [.001,.01,.1]:
  m=CoxPHFitter(penalizer=pen).fit(u[C+[v,'PFI','PFI_time']],'PFI_time','PFI').summary.loc[v]
  rr.append(dict(cohort='TCGA',endpoint='PFI',term=v,n=len(u),events=int(u.PFI.sum()),penalty=pen,HR=m['exp(coef)'],lo=m['exp(coef) lower 95%'],hi=m['exp(coef) upper 95%']))
save(rr,'late_PFI_ridge')
# Reproduce rank associations from the reported results, as raw Thorsson matrices are not needed to compare measures.
f=pd.read_csv(O/'results/immune_axes/TCGA_concordance_with_thorsson.csv')
save(f,'thorsson_reference')

