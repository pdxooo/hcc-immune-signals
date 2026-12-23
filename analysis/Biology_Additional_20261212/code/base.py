from pathlib import Path
import os,sys
D=Path(__file__).resolve().parents[1];PH=D.parent/'Biology_Phase1_20261212'
os.environ['NUMBA_CACHE_DIR']=str(D/'checks/jit')
sys.path.insert(0,str(PH/'code'))
from common import *
from lifelines import CoxPHFitter
from lifelines.utils import concordance_index
exec((PH/'code/meta.py').read_text(encoding='utf-8-sig').split('def study')[0])
def dump(df,nm):
 d=pd.DataFrame(df);assert d.size
 d.to_csv(D/'results'/(nm+'.csv'),index=False,encoding='utf-8-sig')
 return d
def get(n):return pd.read_csv(D/'results'/(n+'.csv'))
def prev(n):return pd.read_csv(A/(n+'.csv'))
allc=F+['LIRI-JP']
def score(c,d):
 x=pd.read_csv(O/'results/immune_axes'/(c.replace('-','_')+'_module_scores.csv'),index_col=0)
 v=z(x.LYM_module_score)
 if 'LYM_module_z' in d:assert np.allclose(v.loc[d.index],d.LYM_module_z,atol=1e-5)
 d=d.copy();d['LYM']=v.loc[d.index]
 assert d.LYM.notna().all()
 return d.join(pd.get_dummies(d.immune_class,dtype=float))
if __name__=='__main__':
 for c in allc:
  d=score(c,inp(c));print(c,d.shape,d.stage_group.value_counts(dropna=False).to_dict())
 print('model inputs OK')
