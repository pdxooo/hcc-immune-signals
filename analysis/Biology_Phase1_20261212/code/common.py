from pathlib import Path
import os,sys,hashlib,json,ast
for k in ['OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS']:os.environ[k]='1'
import numpy as np,pandas as pd
from scipy import stats
from scipy.stats import false_discovery_control as bh
R=Path(__file__).resolve().parents[1];P=R.parents[1];A=R/'results';V=R.parent/'bjc_computational_strengthening_20261028'
B=P/'01_raw_data';O=P/'original';S=B/'public_metadata'
F=['TCGA','GSE14520','GSE76427','CHCC-HBV'];E=dict(zip(F,['PFI','REC','RFS','REC']));C=['stage_II','stage_III_IV','age_10y','female']
def inp(c):return pd.read_csv(R/'inputs'/f'{c}_analysis.csv',index_col=0)
def axes(c):return pd.read_csv(O/'results/immune_axes'/(c.replace('-','_')+'_immune_scores.csv'),index_col=0)
def save(data,name):
 df=pd.DataFrame(data);df.to_csv(A/(name+'.csv'),index=False);return df
def audit_file(p):
 with open(p,'rb') as h:return hashlib.file_digest(h,'sha256').hexdigest()
def lit(filename,key):
 for a in ast.parse((O/'scripts'/filename).read_text(encoding='utf-8-sig')).body:
  if isinstance(a,ast.Assign) and getattr(a.targets[0],'id',None)==key:return ast.literal_eval(a.value)
tam=list(pd.read_csv(O/'results/myeloid_module/TAM_module_genes.csv').gene)
ann=set(sum(lit('08_scrna_myeloid.py','MYELOID_MARKERS').values(),[])+lit('08b_reannotate_myeloid.py','HEP'))
sets=pd.read_csv(O/'data/genesets/genes.txt',sep='\t')
Lset=set(sets.loc[sets['Cell population'].eq('Cytotoxic lymphocytes'),'HUGO symbols']);Mset=set(sets.loc[sets['Cell population'].eq('Monocytic lineage'),'HUGO symbols'])
def adj(df,s='p',dest='q',by=None):
 df[dest]=np.nan
 for ids in (df.groupby(by).groups.values() if by else [df.index]):
  good=df.loc[ids,s].dropna()
  if len(good):df.loc[good.index,dest]=bh(good.to_numpy())
 return df
def data(c,ep):
 d=inp(c);return d[d[ep+'_time'].gt(0)&d[ep].isin([0,1])].dropna(subset=C+['L','M','MLI']).copy()
def z(x):return (x-x.mean())/x.std(ddof=0)
def sheet(i,j):return pd.read_csv(P/'sources'/f'S{i}-{j}.csv')
