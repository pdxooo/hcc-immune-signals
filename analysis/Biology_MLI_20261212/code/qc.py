from base import *
import zipfile
def check():
 st=pd.read_csv(T/'results/single_cell.csv');tc=pd.read_csv(T/'results/TCGA_expression.csv')
 r=[]
 for at in AT:
  a=np.load(T/'local'/f'{at}.npz')
  g=pd.DataFrame(a['a'],columns=list(a['genes'])+['total']);g['subject']=a['pt'];g['cell']=a['label']
  pts=g.groupby('subject');u=pts[genes+['total']].sum()
  x=np.log2(u[genes].div(u.total,axis='index')*1e6+1)
  ll=z(x[sorted(Lset)].mean(axis=1));mm=z(x[sorted(Mset)].mean(axis=1))
  k=st.loc[(st.atlas==at)&(st.scenario=='all')].set_index('reference')
  for nm,y in [('myeloid_among_annotated_immune',g.loc[g.cell>0].groupby('subject').cell.apply(lambda s:(s==1).mean())),('myeloid_among_all_cells',pts.cell.apply(lambda s:(s==1).mean()))]:
   assert len(y)==len(u)
   for j,v in [('negL',-ll),('M',mm),('MLI',mm-ll)]:
    actual=v.corr(y,method='spearman');error=abs(actual-k.loc[nm,j]);assert error<1e-11
    r.append(dict(source=at,check=nm+'_'+j,n=len(y),absolute_error=error))
 old=pd.read_csv(AA/'results/immune_specificity.csv')
 for row in tc.itertuples():
  for v in ['L','M','MLI']:
   p=old[(old.axis==v)&(old.adjustment=='marginal')&(old.feature==row.reference)]
   if len(p):
    err=abs(p.rho.iloc[0]-(-row.negL if v=='L' else getattr(row,v)))
    assert err<1e-12 and row.n==p.n.iloc[0]
    r.append(dict(source='TCGA',check=row.reference+'_'+v,n=row.n,absolute_error=err))
 for row in st.itertuples():
  assert row.delta_negL_n==10000 and row.delta_M_n==10000
 dump(r,'checks')
 print('Independent Spearman checks',len(r),'max diff',max(z['absolute_error'] for z in r))
 paths=[S/'GSE149614_HCC.metadata.updated.txt.gz',S/'GSE149614_HCC.scRNAseq.S71915.count.txt.gz']+[S/('GSE151530_'+f) for f in ['matrix.mtx.gz','barcodes.tsv.gz','genes.tsv.gz','Info.txt.gz']]+[O/'results/scrna'/f'{at}_all_obs.csv' for at in AT]+[AA/'inputs/Thorsson_LIHC.csv',R/'inputs/TCGA_analysis.csv',R/'code/common.py',A/'core/comparisons.csv',AA/'results/locked_contrasts.csv']
 dump([dict(file=p.relative_to(P).as_posix(),sha256=audit_file(p)) for p in paths],'sources')
if __name__=='__main__':check()

