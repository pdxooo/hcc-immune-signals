from base import *
from cox_engine import fit_cox
rng=np.random.default_rng(202612128)
aa=[];mapped=[];nrep=1000
# Same bootstrap patients across score definitions. Per SD of respective score in cohort. Breslow in bootstrap, Efron repeated for points.
for c in F:
 raw=inp(c);alt=axes(c).loc[raw.index];x=raw[C].copy()
 for v in ['L','M','MLI']:
  x[v]=z(raw[v]);x[v+'_ss']=z(alt[v+'_ss'])
  mapped.append(dict(cohort=c,marker=v,SD_primary=raw[v].std(ddof=0),SD_alternative=alt[v+'_ss'].std(ddof=0),rho=stats.spearmanr(x[v],x[v+'_ss']).statistic,opposite_median_sides=np.mean((x[v]>=x[v].median())!=(x[v+'_ss']>=x[v+'_ss'].median()))))
 x['negL']=-x.L
 for ep in ['OS',E[c]]:
  sub=data(c,ep).sort_values(ep+'_time',ascending=False,kind='stable');d=x.loc[sub.index].join(sub[[ep,ep+'_time']]);n=len(d)
  tt=d[ep+'_time'].to_numpy(float);ev=d[ep].to_numpy(float)
  weights=np.r_[np.ones((1,n)),rng.multinomial(n,np.ones(n)/n,size=nrep)]
  fits={};summary={}
  for q in ['L','M','MLI','L_ss','M_ss','MLI_ss','negL']:
   mat=np.ascontiguousarray(d[C+[q]].to_numpy(float));vals=[]
   summary[q]=CoxPHFitter().fit(d[C+[q,ep,ep+'_time']],ep+'_time',ep).params_[q]
   for w in weights:
    try:b,ctr,status=fit_cox(mat,tt,ev,w,0.)
    except np.linalg.LinAlgError:status=1
    vals.append(b[-1] if status==0 and np.isfinite(b[-1]) and abs(b[-1])<10 else np.nan)
   fits[q]=np.asarray(vals)
  for v1,v2 in [('L_ss','L'),('M_ss','M'),('MLI_ss','MLI'),('MLI','negL')]:
   delta=fits[v1]-fits[v2];dist=delta[1:];valid=np.isfinite(dist).sum()
   assert valid>=.95*nrep,(c,ep,v1,valid)
   lo,hi=np.nanquantile(dist,[.025,.975]);se=np.nanstd(dist,ddof=1)
   aa.append(dict(cohort=c,endpoint=ep,n=n,events=int(ev.sum()),score1=v1,score2=v2,HR1_Efron=np.exp(summary[v1]),HR2_Efron=np.exp(summary[v2]),HR1_Breslow=np.exp(fits[v1][0]),HR2_Breslow=np.exp(fits[v2][0]),HR_ratio_Breslow=np.exp(delta[0]),lo=np.exp(lo),hi=np.exp(hi),p=2*stats.norm.sf(abs(delta[0])/se),valid=int(valid)))
 print(c,'done',flush=True)
dump(mapped,'score_concordance')
st=dump(adj(pd.DataFrame(aa),by='score1'),'score_differences')
print(st.query('endpoint=="OS" & score1=="L_ss"').round(4).to_string(index=False))
print('valid min',st.valid.min(),'q min',st.q.min())
