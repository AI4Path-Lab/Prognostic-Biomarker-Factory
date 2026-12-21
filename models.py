"""Batched Efron Cox and binary logistic likelihoods. Higher scores mean higher risk."""
import numpy as np
import pandas as pd
from numba import njit, prange
from scipy.stats import norm, chi2, false_discovery_control
from sklearn.metrics import roc_auc_score
from sksurv.metrics import concordance_index_censored


@njit(cache=True)
def likelihood(x,t,y,b,binary):
    n,p=x.shape
    score=np.zeros(p)
    info=np.zeros((p,p))
    ll=0.
    eta=x@b
    if binary:
        for i in range(n):
            prob=1/(1+np.exp(-eta[i]))
            ll+=y[i]*eta[i]-np.logaddexp(0.,eta[i])
            for j in range(p):
                score[j]+=(y[i]-prob)*x[i,j]
                for k in range(p):
                    info[j,k]+=prob*(1-prob)*x[i,j]*x[i,k]
        return ll,score,info
    # Descending time. Accumulate risk-set and tied-death moments separately.
    shift=eta.max()
    w=np.exp(eta-shift)
    r=0.
    sx=np.zeros(p)
    sxx=np.zeros((p,p))
    dx=np.zeros(p)
    dxx=np.zeros((p,p))
    mean=np.zeros(p)
    i=0
    while i<n:
        time=t[i]
        d=0
        dw=0.
        dx[:]=0.
        dxx[:,:]=0.
        while i<n and t[i]==time:
            r+=w[i]
            if y[i]:
                d+=1
                dw+=w[i]
                ll+=eta[i]-shift
            for j in range(p):
                v=x[i,j]*w[i]
                sx[j]+=v
                if y[i]:
                    score[j]+=x[i,j]
                    dx[j]+=v
                for k in range(p):
                    sxx[j,k]+=v*x[i,k]
                    if y[i]:
                        dxx[j,k]+=v*x[i,k]
            i+=1
        for l in range(d):
            frac=l/d
            den=r-frac*dw
            if den<=0:
                return -np.inf,score,info
            ll-=np.log(den)
            for j in range(p):
                mean[j]=(sx[j]-frac*dx[j])/den
                score[j]-=mean[j]
            for j in range(p):
                for k in range(p):
                    info[j,k]+=(sxx[j,k]-frac*dxx[j,k])/den-mean[j]*mean[k]
    return ll,score,info


@njit(cache=True)
def estimate(x,t,y,binary):
    b=np.zeros(x.shape[1])
    bad=(b,np.nan,np.nan)
    for _ in range(40):
        ll,s,h=likelihood(x,t,y,b,binary)
        if not np.isfinite(ll):
            return bad
        if not len(b):
            return b,ll,np.nan
        try:
            inv=np.linalg.inv(h)
        except Exception:
            return bad
        delta=inv@s
        if np.any(np.diag(inv)<=0) or np.max(np.diag(inv))>1e6:
            return bad
        if np.max(np.abs(delta))<1e-7:
            return b,ll,np.sqrt(inv[-1,-1])
        for j in range(16):
            candidate=b+delta*0.5**j
            new=likelihood(x,t,y,candidate,binary)[0]
            if new>=ll-1e-10:
                b=candidate
                break
        else:
            return bad
    return bad


@njit(cache=True,parallel=True)
def batch(c,g,t,y,binary):
    out=np.empty((g.shape[1],c.shape[1]+3))
    for j in prange(g.shape[1]):
        x=np.empty((len(y),c.shape[1]+1))
        x[:,:-1]=c
        x[:,-1]=g[:,j]
        b,ll,se=estimate(x,t,y,binary)
        out[j,:-2]=b
        out[j,-2]=ll
        out[j,-1]=se
    return out


def metric(y,t,risk,binary):
    if not np.isfinite(risk).all():
        return np.nan
    try:
        if binary:
            return roc_auc_score(y,risk) if len(set(y))==2 else np.nan
        return concordance_index_censored(y.astype(bool),t,risk)[0] if y.sum() else np.nan
    except (ValueError,ZeroDivisionError):
        return np.nan


def bh(p):
    ok=np.isfinite(p)
    q=np.full(len(p),np.nan)
    if ok.any():
        q[ok]=false_discovery_control(p[ok])
    return q


def scan(c,g,y,t,train,binary,a,full=False,preferred=None):
    """Discovery on train only. Return parameters and intermediate tables."""
    ix=train[np.lexsort((y[train],-t[train]))]
    ti,yi=t[ix],y[ix]
    z=c.to_numpy(dtype=float)
    if binary:
        z=np.column_stack([np.ones(len(y)),z])
    initial=z.shape[1]
    while True:
        b,ll,_=estimate(z[ix],ti,yi,binary)
        if np.isfinite(ll):
            break
        if z.shape[1]<=int(binary):
            raise ValueError('Clinical fit failed')
        z=z[:,:-1]
    clinical=z@b
    base=metric(yi,ti,clinical[ix],binary)
    stat='auc' if binary else 'cindex'
    effect='OR' if binary else 'HR'
    meta=dict(n=len(ix),events=int(yi.sum()),terms='|'.join(c.columns[:len(b)-int(binary)]),
              dropped=initial-len(b),baseline=base,AIC=2*(len(b)-ll))
    def table(genes,features,report):
        arr=batch(features[ix],g.loc[:,genes].to_numpy()[ix],ti,yi,binary)
        beta,loglik,se=arr[:,-3:].T
        beta=beta.copy()
        beta[~np.isfinite(loglik)]=np.nan
        p=2*norm.sf(abs(beta/se))
        with np.errstate(over='ignore'):
            df=pd.DataFrame(dict(gene=genes,beta=beta,se=se,lower_CI=np.exp(beta-1.96*se),
                upper_CI=np.exp(beta+1.96*se),p_wald=p,q_bh=bh(p),AIC=2*(features.shape[1]+1-loglik),
                status=np.where(np.isfinite(p),'ok','failed_fit'),**{effect:np.exp(beta)}))
        if report:
            calc=(lambda v: metric(yi,ti,v,True)) if binary else (lambda v: fast_c(yi,ti,v))
            df[stat]=[calc(features[ix]@row[:-3]+g[name].to_numpy()[ix]*row[-3])
                      if np.isfinite(row[-2]) else np.nan for name,row in zip(genes,arr)]
        return df,arr
    uv,_=table(g.columns,z[:,:int(binary)],full)
    eligible=uv[uv.status.eq('ok')].sort_values(['q_bh','p_wald','gene'])
    genes=eligible.gene.head(a.adjusted).tolist()
    if binary and preferred:
        genes=[name for name in preferred if name in g][:a.candidates]
    adj,arr=table(genes,z,True)
    adj['baseline_'+stat]=base
    adj['delta_'+stat]=adj[stat]-base
    adj['lrt_p']=chi2.sf(np.maximum(0,2*(arr[:,-2]-ll)),1)
    adj['lrt_q']=bh(adj.lrt_p)
    adj['delta_AIC']=adj.AIC-meta['AIC']
    good=adj[adj.status.eq('ok')].sort_values(['lrt_p','q_bh','delta_'+stat,'gene'],ascending=[True,True,False,True])
    pool=good[(good['delta_'+stat]>0)|(good.lrt_p<=.10)|(good.q_bh<=.25)]
    if pool.empty:
        pool=good
    pool=pool.head(a.candidates).copy()
    meta.update(n_filtered=g.shape[1],failed_univ=int(uv.status.ne('ok').sum()),
                failed_adj=int(adj.status.ne('ok').sum()),pool=len(pool))
    return meta,uv,adj,pool,clinical,z,arr

@njit(cache=True)
def fast_c(y,t,r):
    # Descending times, censored observations first within each tied time.
    n=len(y)
    order=np.argsort(r)
    rank=np.empty(n,np.int64)
    k=0
    for j in range(n):
        if j==0 or r[order[j]]!=r[order[j-1]]:
            k+=1
        rank[order[j]]=k
    tree=np.zeros(n+1,np.int64)
    counts=np.zeros(n+1,np.int64)
    pairs=0
    wins=0.
    i=0
    while i<n:
        end=i
        while end<n and t[end]==t[i]:
            end+=1
        cases=i
        while cases<end and y[cases]==0:
            cases+=1
        for j in range(i,end):
            if j==cases:
                for h in range(cases,end):
                    pairs+=cases
                    wins+=counts[rank[h]]*.5
                    p=rank[h]-1
                    while p>0:
                        wins+=tree[p]
                        p-=p & -p
            p=rank[j]
            counts[p]+=1
            while p<=n:
                tree[p]+=1
                p+=p & -p
        i=end
    return wins/pairs if pairs else np.nan
