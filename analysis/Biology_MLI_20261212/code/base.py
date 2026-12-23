from pathlib import Path
import sys, gzip, hashlib
T=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(T.parent/'Biology_Phase1_20261212'/'code'))
from common import *
AA=T.parent/'Biology_Additional_20261212'
AT=['GSE149614','GSE151530']
genes=sorted(Lset)+sorted(Mset)
assert len(set(genes))==14 and len(Lset)==7 and len(Mset)==7
def dump(x,k):
 pd.DataFrame(x).to_csv(T/'results'/(k+'.csv'),index=False,encoding='utf-8-sig')
def prepare(at):
 d=pd.read_csv(O/'results/scrna'/f'{at}_all_obs.csv',index_col=0)
 assert d.index.is_unique
 d=d[d.tissue=='Tumor'].copy()
 if at==AT[0]:
  m=pd.read_csv(S/(at+'_HCC.metadata.updated.txt.gz'),sep='\t').set_index('Cell')
  assert d.compartment.equals(m.celltype.loc[d.index]) and (m.loc[d.index,'patient']==d.patient_id).all()
  assert (m.loc[d.index,'site']=='Tumor').all()
  cellmap={'Myeloid':1,'T/NK':2,'B':3}
 else:
  m=pd.read_csv(S/(at+'_Info.txt.gz'),sep='\t')
  bc=pd.read_csv(S/'GSE151530_barcodes.tsv.gz',header=None)[0]
  assert (m.Cell==bc).all()
  m.index=m.S_ID+'_'+m.Cell
  assert m.index.is_unique and (m.loc[d.index,'Sample']==d.sample_id).all() and (m.loc[d.index,'Type']==d.compartment).all()
  cellmap={'TAMs':1,'T cells':2,'B cells':3}
 d['label']=d.compartment.map(cellmap).fillna(0).astype(int)
 assert set(d.label)=={0,1,2,3} and d.patient_id.notna().all() and d.groupby('sample_id').patient_id.nunique().max()==1
 return d,m

