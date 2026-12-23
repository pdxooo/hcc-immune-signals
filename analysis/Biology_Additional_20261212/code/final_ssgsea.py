from base import *
s=get('ssgsea_refit');pairs=get('ssgsea_recompute')
es=pd.read_csv(D/'inputs/TCGA_es_ordered.csv',index_col=0).reindex(inp('TCGA').index);prior=axes('TCGA').reindex(es.index)
assert not es.isnull().any().any()
L=z(es['Cytotoxic lymphocytes']);M=z(es['Monocytic lineage'])
for name,val in [('L',L),('M',M),('MLI',M-L)]:
 ix=(pairs.cohort=='TCGA')&(pairs.score==name)
 prv=prior[name+'_ss'];err=abs(val-prv)
 pairs.loc[ix,['matrix_columns','mean_abs_zdiff','max_abs_zdiff','rho_rebuilt_vs_old','rho_rebuilt_vs_mean']]=[59427,err.mean(),err.max(),stats.spearmanr(val,prv).statistic,stats.spearmanr(val,prior[name]).statistic]
 for e in ['OS','PFI']:
  d=data('TCGA',e);d['score']=val.loc[d.index]
  g=CoxPHFitter().fit(d[C+['score',e,e+'_time']],e+'_time',e).summary.loc['score']
  s.loc[(s.marker==name)&(s.cohort=='TCGA')&(s.endpoint==e),['HR','lo','hi']]=g[['exp(coef)','exp(coef) lower 95%','exp(coef) upper 95%']].to_numpy()
s['delta']=s.HR-s.original
print(pairs.query('cohort=="TCGA"').round(7).to_string(index=False));print('max HR shift',s.delta.abs().max())
dump(s,'ssgsea_original_background');dump(pairs,'ssgsea_scores_verified')
pooled=[]
for label,g in [('as_submitted',s),('cached_background_sensitivity',get('ssgsea_refit'))]:
 for (v,ep),u in g.groupby(['marker',g.endpoint.eq('OS')]):
  pooled.append(dict(type=label,term=v,outcome=('OS' if ep else 'mixed'),**pool(u)))
print(dump(pooled,'ssgsea_meta').query('term=="L" and outcome=="OS"').round(4).iloc[:,:13].to_string(index=False))

