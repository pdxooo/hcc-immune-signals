from common import *
key=['patient_id','sample_id'];ref='FCN1+ monocyte'
rng=np.random.default_rng(20261212)
final=[];audit=[];differences=[];glist=[]
for tag in ['GSE149614','GSE151530']:
 d=pd.read_csv(R/'inputs'/f'{tag}_raw_aggregate.csv')
 assert d.groupby(['sample_id','myeloid_state']).size().max()==1
 mult=d.groupby('patient_id').sample_id.nunique();d['singleton']=d.patient_id.map(mult).eq(1)
 scores={'full':tam,'exclude_annotation':sorted(set(tam)-ann),'exclude_annotation_axis':sorted(set(tam)-ann-Mset-Lset)}
 cpms=d[tam].div(d.UMI,axis=0)*1e6
 for name,gs in scores.items():
  d[name]=np.log2(cpms[gs]+1).mean(axis=1)
  glist.append(dict(atlas=tag,score=name,n_genes=len(gs),genes=' '.join(gs),removed=' '.join(sorted(set(tam)-set(gs)))))
 d['fraction_no_ann']=np.log2(1+cpms[scores['exclude_annotation']].sum(axis=1))
 d['old_per_cell']=d.oldscore
 for test,min_cells in [('main',5),('10_cells',10),('20_cells',20),('single_biopsy',5),('first_label',5)]:
  if tag=='GSE149614' and test in ['single_biopsy','first_label']:continue
  t=d[d.cells.ge(min_cells)].copy()
  if test=='single_biopsy':t=t[t.singleton]
  if test=='first_label':t=t[t.singleton|t.sample_id.str.endswith('a')]
  for state in ['C1Q+ TAM','SPP1+ TAM']+(['Kupffer-like'] if tag=='GSE149614' else []):
   left=t[t.myeloid_state==state].set_index(key);right=t[t.myeloid_state==ref].set_index(key)
   paired=left.index.intersection(right.index)
   audit.append(dict(atlas=tag,subset=test,state=state,all_patients=len(mult),total_samples=d.sample_id.nunique(),min_cells=min_cells,left_eligible=len(left),ref_eligible=len(right),paired_samples=len(paired),patients=paired.get_level_values(0).nunique()))
   for name in [*scores,'fraction_no_ann','old_per_cell']:
    delta=(left.loc[paired,name]-right.loc[paired,name]).groupby(level=0).mean()
    if not len(delta):continue
    for pat,val in delta.items():differences.append(dict(atlas=tag,analysis=test,score=name,state=state,patient=pat,delta=val))
    n=len(delta);ci=np.quantile(np.median(rng.choice(delta.to_numpy(),size=(5000,n),replace=True),axis=1),[.025,.975])
    final.append(dict(atlas=tag,analysis=test,score=name,state=state,reference=ref,min_cells=min_cells,n_pairs=len(paired),patients=n,higher=int(sum(delta>0)),median_delta=np.median(delta),lo=ci[0],hi=ci[1],p=stats.wilcoxon(delta,method='exact').pvalue if n>=5 else np.nan))
save(audit,'cell_eligibility');save(glist,'cell_genes');save(differences,'cell_patient_diff')
df=adj(pd.DataFrame(final),by=['analysis','score']); save(df,'cell_result')
print(df.query('analysis=="main" or (atlas=="GSE151530" and analysis=="single_biopsy" and score=="exclude_annotation")')[['atlas','analysis','score','state','patients','higher','median_delta','q']].round(5).to_string(index=False))
print('excluded:',set(tam)&ann)
