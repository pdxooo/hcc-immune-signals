from base import *
import warnings
B=10000
cols=['negL','M','MLI','delta_negL','delta_M','delta_abs_L','delta_abs_M','partial_MLI_given_L','partial_M_given_L']
def rankstd(a):
 v=stats.rankdata(a,axis=-1);v-=v.mean(axis=-1,keepdims=True)
 return v/np.sqrt((v*v).sum(axis=-1,keepdims=True))
def pc(ab,ac,bc):return (ab-ac*bc)/np.sqrt((1-ac**2)*(1-bc**2))
def corr(v,y):
 with np.errstate(invalid='ignore',divide='ignore'):
  l,m,b=rankstd(v);w=rankstd(y)
  def dot(a,c):return (a*c).sum(axis=-1)
  r=dot(w,l);s=dot(w,m);u=dot(w,b)
  return np.stack([-r,s,u,u+r,u-s,abs(u)-abs(r),abs(u)-abs(s),pc(u,dot(l,b),r),pc(s,dot(l,m),r)],axis=-1)
def calc(raw):
 x=np.log2(1+raw[...,:14]*1e6/raw[...,14:15])
 l=x[...,:7].mean(-1);m=x[...,7:].mean(-1)
 def standard(v):return (v-v.mean(axis=-1,keepdims=True))/v.std(axis=-1,keepdims=True)
 return np.stack([standard(l),standard(m),standard(m)-standard(l)],axis=0)
def verify(v,y,arr):
 for ref,zv in zip(arr,[-v[0],v[1],v[2]]):assert abs(ref-stats.spearmanr(zv,y).statistic)<1e-10
def summary(at,scenario,ref,v,y,resample=True):
 n=len(y);assert np.isfinite(v).all() and np.isfinite(y).all()
 out=corr(v,y);verify(v,y,out)
 row=dict(atlas=at,scenario=scenario,reference=ref,n=n,**dict(zip(cols,out)))
 if resample:
  # keep original cohort scaling, resample patients in pairs
  rng=np.random.default_rng(202612129)
  boot=np.concatenate([corr(v[:,ix],y[ix]) for ix in [rng.integers(n,size=(500,n)) for _ in range(B//500)]])
  for j,col in enumerate(cols):
   a=boot[:,j];good=a[np.isfinite(a)]
   row[col+'_n']=len(good)
   row[col+'_lo'],row[col+'_hi']=np.quantile(good,[.025,.975])
   if col in ['delta_negL','delta_M']:
    row[col+'_sim_lo'],row[col+'_sim_hi']=np.quantile(good,[.025/4,1-.025/4])
 return row
def grouped(dat,idx,n,choose=None):
 if choose is not None:dat=dat[choose];idx=idx[choose]
 return np.stack([np.bincount(idx,weights=t,minlength=n) for t in dat.T],axis=1)
def get(at):
 x=np.load(T/'local'/f'{at}.npz')
 assert list(x['genes'])==genes
 raw,label=x['a'],x['label'];cell=np.column_stack([label==1,label>0,np.ones(len(label),int)])
 pt,pidx=np.unique(x['pt'],return_inverse=True);sm,sidx=np.unique(x['sm'],return_inverse=True)
 return raw,cell,pidx,sidx,len(pt),len(sm)
def avg_samples(v,idx,n):
 return np.column_stack([np.bincount(idx,weights=a,minlength=n) for a in v.T])/np.bincount(idx,minlength=n)[:,None]
def run(at):
 raw,cell,pidx,sidx,npats,nsamp=get(at)
 pt=grouped(raw,pidx,npats);freq=grouped(cell,pidx,npats)
 assert (freq[:,1]>0).all()
 # preexisting labels provide the numerator and denominator independently of our scores
 v=calc(pt)
 sc=[];jack=[];cross=[]
 for tag,cut in [('all',0),('immune_ge20',20),('immune_ge100',100)]:
  use=freq[:,1]>=cut
  for ytag,k in [('myeloid_among_annotated_immune',1),('myeloid_among_all_cells',2)]:
   y=freq[:,0]/freq[:,k]
   sc.append(summary(at,tag,ytag,v[:,use],y[use]))
   if tag=='all' and k==1:
    for i in range(npats):
     sub=np.arange(npats)!=i
     jack.append(summary(at,'leave_one_out',ytag,calc(pt[sub]),y[sub],False))
    # additional check: include within-atlas restandardization in each patient bootstrap
    brng=np.random.default_rng(8123420)
    draws=[]
    for _ in range(B//500):
     ind=brng.integers(npats,size=(500,npats))
     draws.append(corr(calc(pt[ind]),y[ind]))
    u=np.concatenate(draws);u=np.where(np.isfinite(u),u,np.nan)
    extra={'atlas':at,'n':npats,'bootstraps':B}
    for j,k2 in enumerate(cols):extra[k2+'_lo'],extra[k2+'_hi']=np.nanquantile(u[:,j],[.025,.975])
    cross.append(extra)
 # sample sensitivity: each available biopsy contributes the same weight within person
 sp=grouped(raw,sidx,nsamp);f=grouped(cell,sidx,nsamp)
 which=np.array([pidx[np.nonzero(sidx==j)[0][0]] for j in range(nsamp)])
 assert all(len(np.unique(pidx[sidx==j]))==1 for j in range(nsamp))
 ok=f[:,1]>0
 assert len(np.unique(which[ok]))==npats
 cp=sp[ok,:14]*1e6/sp[ok,14:15]
 pseudo=np.column_stack([avg_samples(cp,which[ok],npats),np.full(npats,1e6)])
 y=avg_samples((f[ok,0]/f[ok,1])[:,None],which[ok],npats).flatten()
 sc.append(summary(at,'equal_sample_weight','myeloid_among_annotated_immune',calc(pseudo),y))
 tab=dict(atlas=at,patients=npats,samples=nsamp,empty_samples=(~ok).sum(),min_immune=int(freq[:,1].min()),max_immune=int(freq[:,1].max()),below20=int((freq[:,1]<20).sum()),below100=int((freq[:,1]<100).sum()))
 return sc,jack,cross,tab
def split(at,N=500):
 raw,cell,idx,sidx,n,ns=get(at)
 rng=np.random.default_rng(202612135)
 groups=[np.flatnonzero(sidx==j) for j in range(ns)]
 results=[]
 total=grouped(cell,idx,n);rawall=grouped(raw,idx,n)
 for i in range(N):
  mask=np.zeros(len(idx),bool)
  for g in groups:mask[rng.permutation(g)[:len(g)//2]]=True
  r1=grouped(raw,idx,n,mask);f1=grouped(cell,idx,n,mask)
  for j,(r,f) in enumerate([(r1,total-f1),(rawall-r1,f1)]):
   ok=(f[:,1]>0)&(r[:,14]>0)
   ratio=f[ok,0]/f[ok,1]
   results.append(dict(atlas=at,repeat=i+1,side=j+1,n=ok.sum(),**dict(zip(cols,corr(calc(r[ok]),ratio)))))
 return results
if __name__=='__main__':
 main=[];checks=[];extra=[];quality=[];spl=[]
 for at in AT:
  rows,jack,cr,tab=run(at)
  main.extend(rows);checks.extend(jack);extra.extend(cr);quality.append(tab)
  print(at,tab,pd.DataFrame(rows)[['scenario','n']+cols[:6]].round(3).to_string(index=False),flush=True)
  spl.extend(split(at))
 dump(main,'single_cell');dump(extra,'rescale_robustness');dump(quality,'cohort_quality')
 def summarize(df,name):
  ls=[]
  for at,g in pd.DataFrame(df).groupby('atlas'):
   for k in cols:
    p=g[k].quantile([0,.025,.5,.975,1])
    ls.append(dict(atlas=at,metric=k,repeats=len(g),n_min=g.n.min(),n_max=g.n.max(),minimum=p[0],q025=p[.025],median=p[.5],q975=p[.975],maximum=p[1],positive=(g[k]>0).mean()))
  dump(ls,name)
 summarize(spl,'split_cells');summarize(checks,'leave_one_out')

