from base2 import *
from numba import njit
from scipy.cluster.hierarchy import linkage,fcluster
from scipy.spatial.distance import squareform
from collections import Counter
@njit
def fast(order,start,counts,u,v):
 m,n=order.shape
 a=np.zeros(m);b=np.zeros(m)
 for i in range(m):
  pos=0;ss=0.;j=0
  while j<n:
   ct=0;x=0.;y=0.
   while True:
    k=order[i,j];ct+=counts[k];x+=u[k];y+=v[k];j+=1
    if j==n or start[i,j]:break
   rank=pos+(ct-n)/2
   ss+=ct*rank*rank
   a[i]+=x*rank;b[i]+=y*rank;pos+=ct
  if ss:
   a[i]/=np.sqrt(ss);b[i]/=np.sqrt(ss)
 return a,b
rng=np.random.default_rng(4726901)
q=pd.read_csv(O/'results/myeloid_module/genomewide_rho_with_axes.csv');genes=np.array(q.gene)
X=expr('TCGA')[genes].values;d=inp('TCGA');n=len(d)
assert len(genes)==10515 and np.isfinite(X).all()
order=np.ascontiguousarray(np.argsort(X.T,axis=1).astype('int32'));vals=np.take_along_axis(X.T,order,axis=1)
start=np.ascontiguousarray(np.diff(vals,axis=1,prepend=-np.inf)!=0)
def one(ids):
 cnt=np.bincount(ids,minlength=n)
 def std(x):
  y=stats.rankdata(x[ids]);y=y-y.mean()
  return np.bincount(ids,y/np.linalg.norm(y),minlength=n)
 a,b=fast(order,start,cnt,std(d.M.values),std(d.L.values))
 sel=np.flatnonzero((a>=.60)&(a-b>=.20));size=len(sel)
 if len(sel)>400:sel=sel[np.argsort(-a[sel])[:400]]
 forced='C1QA' not in genes[sel]
 if forced:sel=np.r_[sel,np.flatnonzero(genes=='C1QA')]
 rr=np.corrcoef(stats.rankdata(X[np.ix_(ids,sel)],axis=0).T)
 if len(sel)<2:return a,b,size,{'C1QA'},forced,0.70
 tree=linkage(squareform(np.clip(1-np.abs(rr),0,1),checks=False),method='average')
 for t in np.arange(.70,.19,-.02):
  f=fcluster(tree,t=t,criterion='distance')
  g=set(genes[sel][f==f[list(genes[sel]).index('C1QA')]])
  if len(g)<=60:return a,b,size,g,forced,round(t,2)
 raise RuntimeError('no solution')
a,b,size,g,forced,t=one(np.arange(n))
print('baseline',size,len(g),t,g^set(tam),np.max(abs(a-q.rho_M)),np.max(abs(b-q.rho_L)),flush=True)
assert g==set(tam) and size==91
cnt=Counter();rows=[]
for i in range(1000):
 ids=rng.choice(n,n);a,b,size,g,forced,t=one(ids)
 if i<2:
  for j in range(0,len(genes),157):
   assert abs(stats.spearmanr(X[ids,j],d.M.values[ids]).statistic-a[j])<1e-8
 cnt.update(g);rows.append(dict(draw=i+1,candidates=size,anchor_forced=forced,cut=t,size=len(g),shared=len(g&set(tam)),jaccard=len(g&set(tam))/len(g|set(tam)),members=' '.join(sorted(g))))
 if (i+1)%100==0:print(i+1,flush=True)
a=write2(rows,'Rebuild');print(a.quantile([.025,.5,.975],numeric_only=True) if False else a[['size','shared','jaccard']].quantile([.025,.5,.975]))
b=write2([dict(gene=k,original=k in tam,draws=cnt[k],fraction=cnt[k]/1000) for k in sorted(genes,key=lambda k:(k not in tam,-cnt[k],k))],'Inclusion')
print('genes >=80%',sum(b.original&(b.fraction>=.8)),b[b.original].fraction.median(),'forced',a.anchor_forced.sum(),flush=True)
r=[]
for c in F:
 zc=expr(c);xx=zc[sorted(set(zc)&set(tam))].values;tri=np.triu_indices(xx.shape[1],1)
 def rho(ids):return np.median(np.corrcoef(stats.rankdata(xx[ids],axis=0).T)[tri])
 v=rho(np.arange(len(xx)));vs=[rho(rng.choice(len(xx),len(xx))) for _ in range(1000)]
 lo,hi=np.quantile(vs,[.025,.975]);r.append(dict(cohort=c,n=len(xx),genes=xx.shape[1],rho=v,lo=lo,hi=hi))
print(write2(r,'Coexpression'))

