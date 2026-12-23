from base import *
from scipy.special import softmax,logsumexp
from scipy.optimize import minimize
import warnings
rng=np.random.default_rng(628510)
nimp=50
aa=[];ff=[];impcheck=[];missingcomp=[]
def impute_matrix(d,ep):
 ts=d[ep+'_time'].to_numpy();ev=d[ep].to_numpy()
 order=np.unique(ts);h=np.cumsum([sum(ev[ts==t])/sum(ts>=t) for t in order])
 y=d.stage_group.map({'I':0,'II':1,'III-IV':2}).to_numpy()
 xx=np.column_stack([np.ones(len(d)),z(d[['age_10y','female','L','M']]),ev,h[np.searchsorted(order,ts)]])
 known=np.isfinite(y);x=xx[known];p=x.shape[1];Y=np.eye(3)[y[known].astype(int)]
 penalty=np.ones(2*p)/6.25;penalty[[0,p]]=1/25
 def obj(b):
  u=np.column_stack([np.zeros(len(x)),x@b.reshape(2,p).T]);prob=softmax(u,axis=1)
  return logsumexp(u,axis=1).sum()-np.sum(u*Y)+np.sum(b**2*penalty)/2,((prob[:,1:]-Y[:,1:]).T@x).ravel()+penalty*b
 opt=minimize(obj,np.zeros(2*p),jac=True,method='BFGS',options={'gtol':1e-6})
 assert np.linalg.norm(opt.jac)<1e-4
 probs=softmax(np.column_stack([np.zeros(len(x)),x@opt.x.reshape(2,p).T]),axis=1)[:,1:]
 H=np.diag(penalty)
 for xp,pp in zip(x,probs):H+=np.kron(np.diag(pp)-np.outer(pp,pp),np.outer(xp,xp))
 bdraw=rng.multivariate_normal(opt.x,np.linalg.inv(H),size=nimp).reshape(nimp,2,p)
 logits=np.einsum('np,mkp->mnk',xx[~known],bdraw)
 probs=softmax(np.concatenate([np.zeros((*logits.shape[:2],1)),logits],axis=2),axis=2)
 return np.sum(rng.random((*probs.shape[:2],1))>np.cumsum(probs,axis=2),axis=2)
def fit(d,ep):
 r={}
 for ss in [['L'],['M'],['MLI'],['L','M']]:
  f=CoxPHFitter().fit(d[C+ss+[ep,ep+'_time']],ep+'_time',ep)
  for var in ss:r[('_'.join(ss),var)]=[f.params_[var],f.variance_matrix_.loc[var,var]]
 return r
for c in F:
 for ep in ['OS',E[c]]:
  src=inp(c);d=src.loc[src[ep].isin([0,1])&src[ep+'_time'].gt(0)].copy()
  bad=d.stage_group.isna()
  for flag in [True,False]:
   g=d.loc[bad==flag]
   missingcomp.append(dict(cohort=c,endpoint=ep,missing_stage=flag,n=len(g),events=int(g[ep].sum()),age=g.age.mean(),L=g.L.mean(),M=g.M.mean(),MLI=g.MLI.mean(),female=g.female.sum()))
  cc=fit(d[~bad],ep)
  meta=dict(cohort=c,endpoint=ep,missing=int(sum(bad)))
  cond={'complete':[cc]}
  if bad.any():
   draws=impute_matrix(d,ep)
   impcheck.append(dict(**meta,M=nimp,**{f'mean_number_{k}':(draws==j).sum(axis=1).mean() for j,k in enumerate(['I','II','III_IV'])}))
   for nm,codes in [('all_I',[np.zeros(sum(bad))]),('all_III_IV',[np.full(sum(bad),2)]),('imputed',draws)]:
    fits=[]
    for y in codes:
     g=d.copy();g.loc[bad,'stage_II']=(y==1).astype(float);g.loc[bad,'stage_III_IV']=(y==2).astype(float)
     with warnings.catch_warnings(record=True) as w:
      warnings.simplefilter('always');fits.append(fit(g,ep));assert not w,[str(k.message) for k in w]
    cond[nm]=fits
  else:
   for nm in ['all_I','all_III_IV','imputed']:cond[nm]=[cc]
  for nm,ls in cond.items():
   for k in cc:
    bv=np.array([f[k][0] for f in ls]);U=np.mean([f[k][1] for f in ls]);mean=bv.mean()
    W=(1+1/len(bv))*bv.var(ddof=1) if len(bv)>1 else 0
    se=(U+W)**.5;df=(len(bv)-1)*((U+W)/W)**2 if W>0 else np.inf;cut=stats.t.ppf(.975,df)
    q=d[~bad] if nm=='complete' else d
    aa.append(dict(**meta,scenario=nm,n=len(q),events=int(q[ep].sum()),model=k[0],term=k[1],HR=np.exp(mean),lo=np.exp(mean-cut*se),hi=np.exp(mean+cut*se),SElog=se,imputation_var_share=W/(U+W),fits=len(ls)))
  print('ok',meta,flush=True)
s=dump(aa,'stage_sensitivity');dump(impcheck,'stage_imputation');dump(missingcomp,'stage_missing')
for (nm,model,term),g in s.query('endpoint=="OS"').groupby(['scenario','model','term']):
 for name,co in [('four',F),('external',F[1:])]:
  u=g[g.cohort.isin(co)].copy();u['lo']=u.HR*np.exp(-1.95996398454*u.SElog);u['hi']=u.HR*np.exp(1.95996398454*u.SElog)
  ff.append(dict(scenario=nm,model=model,term=term,group=name,patients=u.n.sum(),deaths=u.events.sum(),**pool(u)))
f=dump(ff,'stage_meta');print(f.query('term=="L" and group=="four"')[['scenario','model','patients','deaths','REML_HR','HK_lo','HK_hi','mHK_lo','mHK_hi']].round(4).to_string(index=False))
