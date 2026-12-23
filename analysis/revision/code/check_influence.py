"""Recheck patient-level correlations for the response to comment 31. Run in the existing project tree."""
from pathlib import Path
import numpy as np,pandas as pd
w=Path(__file__).resolve().parent
import os
d=np.load(Path(os.environ.get('HCC_CELL_DIR',w.parents[1]/'Biology_MLI_20261212/local'))/'GSE151530.npz')
pid,ip=np.unique(d['pt'],return_inverse=True)
assert len(pid)==25
def total(v):
 return np.bincount(ip,weights=v)
y=total(d['label']==1)/total(d['label']>0)
z=np.column_stack([total(g) for g in d['a'].T])
x=np.log2(1+z[:,:14]*1e6/z[:,14:15])
v=np.column_stack([x[:,:7].mean(1),x[:,7:].mean(1)])
l,m=((v-v.mean(0))/v.std(0)).T
full=pd.DataFrame({'minusL':-l,'M':m,'MLI':m-l,'fraction':y})
def calculate(q):
 a,b,c=q.rank().corr().values[-1,:3]
 return (a,b,c,c-a,c-b)
all25=calculate(full)
loo=np.array([calculate(full.drop(index=i)) for i in range(25)])
print('minus L, M, MLI, MLI minus (minus L), MLI minus M')
print('all',all25)
print('LOO fixed scaling minimum',loo.min(0),'maximum',loo.max(0))
assert np.allclose([all25[0],all25[2],all25[3]],[.37,.82,.45],atol=.005)
assert np.allclose([loo.min(0)[3],loo.max(0)[3]],[.39,.52],atol=.005)
assert np.allclose([loo.min(0)[2],loo.max(0)[2]],[.80,.87],atol=.005)
print('Additional exploratory check only, omitting highest 5 fractions as a group',calculate(full.nsmallest(20,'fraction')))
print('Highest five values:',np.sort(y)[-5:])