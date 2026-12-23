"""Small weighted Breslow Cox solver; numerical verification is mandatory before use."""
import numpy as np
from numba import njit

@njit(cache=True)
def objective(x,t,e,w,b,alpha,derivatives=True):
    n,p=x.shape
    g=-alpha*b.copy(); H=np.eye(p)*alpha
    ll=-.5*alpha*np.dot(b,b)
    s0=0.;s1=np.zeros(p);s2=np.zeros((p,p))
    i=0
    while i<n:
        j=i+1
        while j<n and t[j]==t[i]: j+=1
        for k in range(i,j):
            r=w[k]*np.exp(np.dot(x[k],b));s0+=r
            for a in range(p):
                s1[a]+=r*x[k,a]
                for c in range(p):s2[a,c]+=r*x[k,a]*x[k,c]
        d=0.
        for k in range(i,j):
            de=w[k]*e[k];d+=de;ll+=de*np.dot(x[k],b)
            for a in range(p):g[a]+=de*x[k,a]
        if d>0:
            if s0<=0 or not np.isfinite(s0):return -np.inf,g,H
            ll-=d*np.log(s0)
            for a in range(p):
                g[a]-=d*s1[a]/s0
                for c in range(p):H[a,c]+=d*(s2[a,c]/s0-s1[a]*s1[c]/s0**2)
        i=j
    return ll,g,H

@njit(cache=True)
def fit_cox(x,t,e,w,alpha=1.):
    n,p=x.shape;sw=w.sum()
    mu=np.zeros(p);sd=np.ones(p)
    for a in range(p):
        mu[a]=np.dot(w,x[:,a])/sw
        v=np.dot(w,(x[:,a]-mu[a])**2)/sw
        if v>1e-12:sd[a]=np.sqrt(v)
    z=(x-mu)/sd
    b=np.zeros(p);status=1
    for iteration in range(60):
        ll,g,H=objective(z,t,e,w,b,alpha)
        if np.max(np.abs(g))<1e-7:status=0;break
        step=np.linalg.solve(H,g)
        rate=1.
        accepted=False
        for ls in range(30):
            trial=b+rate*step
            ll2,_,_=objective(z,t,e,w,trial,alpha)
            if np.isfinite(ll2) and ll2>=ll-1e-10:
                b=trial;accepted=True;break
            rate*=.5
        if not accepted:status=2;break
        if np.max(np.abs(rate*step))<1e-8:status=0;break
    beta=b/sd
    return beta,np.dot(mu,beta),status

@njit(cache=True)
def concordance_counts(t,e,r,w):
    concordant=0.;comparable=0.
    for i in range(len(t)):
        if w[i]==0:continue
        for j in range(i+1,len(t)):
            if w[j]==0:continue
            early=-1;late=-1
            if t[i]<t[j] and e[i]==1:early=i;late=j
            elif t[j]<t[i] and e[j]==1:early=j;late=i
            elif t[i]==t[j] and e[i]!=e[j]:
                if e[i]==1:early=i;late=j
                else:early=j;late=i
            if early<0:continue
            v=w[i]*w[j];comparable+=v
            d=r[early]-r[late]
            if abs(d)<=1e-8:concordant+=.5*v
            elif d>0:concordant+=v
    return concordant,comparable

def cindex(t,e,r,w=None):
    if w is None:w=np.ones(len(t))
    a,b=concordance_counts(np.asarray(t,float),np.asarray(e,float),np.asarray(r,float),np.asarray(w,float))
    return a/b if b else np.nan

def fit(x,t,e,w=None):
    x=np.ascontiguousarray(x,dtype=float);t=np.asarray(t,float);e=np.asarray(e,float)
    if w is None:w=np.ones(len(t))
    o=np.argsort(-t,kind='stable')
    return fit_cox(x[o],t[o],e[o],np.asarray(w,float)[o])

def baseline(x,t,e,b,center):
    lp=np.asarray(x)@b-center
    times=np.unique(t[np.asarray(e)==1]);haz=[]
    for tm in times:haz.append(np.sum((t==tm)*e)/np.exp(lp[t>=tm]).sum())
    return times,np.cumsum(haz)

def survival_at(x,b,center,bt,bh,tm):
    i=np.searchsorted(bt,tm,side='right')-1
    h=bh[i] if i>=0 else 0.
    return np.exp(-h*np.exp(np.asarray(x)@b-center))
