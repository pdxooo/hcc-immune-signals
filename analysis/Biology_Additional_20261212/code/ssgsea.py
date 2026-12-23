from base import *
sys.path.insert(0,str(D/'checks/deps'))
import gseapy as gp,gc
assert gp.__version__=='1.3.1'
gene_sets={k:v['HUGO symbols'].tolist() for k,v in sets.groupby('Cell population')}
pairs=[];fits=[]
for c in F:
 d=inp(c);s=axes(c).loc[d.index]
 if c=='TCGA':
  ar=np.load(P/'01_raw_data/TCGA.npz',allow_pickle=True)
  x=pd.DataFrame(ar['values'].T,index=ar['samples'],columns=ar['genes']).loc[d.index]
 elif c=='CHCC-HBV':x=pd.read_parquet(O/'data/processed/chcc_hbv_expr_tumor.parquet').loc[d.index]
 else:x=pd.read_parquet(R/'inputs'/(c+'.parquet')).loc[d.index]
 assert x.index.is_unique and x.columns.is_unique
 print(c,x.shape,flush=True)
 ss=gp.ssgsea(data=x.T,gene_sets=gene_sets,outdir=None,sample_norm_method='rank',no_plot=True,threads=4,seed=0,min_size=1,verbose=False)
 es=ss.res2d.pivot(index='Name',columns='Term',values='ES').astype(float).reindex(x.index)
 u=z(es['Cytotoxic lymphocytes']);v=z(es['Monocytic lineage'])
 for nm,val in [('L',u),('M',v),('MLI',v-u)]:
  old=s[nm+'_ss'];err=abs(val-old)
  pairs.append(dict(cohort=c,score=nm,n=len(d),matrix_columns=x.shape[1],mean_abs_zdiff=err.mean(),max_abs_zdiff=err.max(),rho_rebuilt_vs_old=stats.spearmanr(val,old).statistic,rho_rebuilt_vs_mean=stats.spearmanr(val,d[nm]).statistic))
  for ep in ['OS',E[c]]:
   g=data(c,ep);g['value']=val.loc[g.index]
   fit=CoxPHFitter().fit(g[C+['value',ep,ep+'_time']],ep+'_time',ep).summary.loc['value']
   t=prev('scoring_sensitivity');oldHR=t[(t.cohort==c)&(t.endpoint==ep)&(t.score==nm+'_ss')].iloc[0]
   fits.append(dict(cohort=c,endpoint=ep,marker=nm,n=len(g),events=int(g[ep].sum()),HR=fit['exp(coef)'],lo=fit['exp(coef) lower 95%'],hi=fit['exp(coef) upper 95%'],original=oldHR.HR,delta=fit['exp(coef)']-oldHR.HR))
 del ss,x,es;gc.collect()
print(dump(pairs,'ssgsea_recompute').round(6).to_string(index=False));q=dump(fits,'ssgsea_refit');print(q.delta.abs().max())
