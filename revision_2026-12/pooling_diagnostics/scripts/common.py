import numpy as np
from scipy.stats import rankdata, norm
def ranks(X): return rankdata(X, axis=-1)
def auc_rows(X, y):
    """AUROC per row of X (reps x N), y fixed 0/1."""
    p = int(y.sum()); q = len(y)-p; return (ranks(X)[..., y==1].sum(-1) - p*(p+1)/2)/(p*q)
def strat_rows(X, y, g):
    n = w = 0
    for k in np.unique(g):
        m = g==k; p = y[m].sum(); q = m.sum()-p
        if p==0 or q==0: continue
        n = n + auc_rows(X[..., m], y[m])*p*q; w += p*q
    return n/w
def p_pooled(X, y):
    p = y.sum(); q = len(y)-p; z = (auc_rows(X,y)-.5)/np.sqrt((len(y)+1)/(12*p*q)); return 2*norm.sf(abs(z))
def p_strat(X, y, g):
    v = w = 0
    for k in np.unique(g):
        m = g==k; p = y[m].sum(); q = m.sum()-p; v += p*q*(m.sum()+1)/12; w += p*q
    z = (strat_rows(X,y,g)-.5)/(np.sqrt(v)/w); return 2*norm.sf(abs(z))
def zscore(X, g):
    Z = X.copy()
    for k in np.unique(g):
        m = g==k; Z[..., m] = (X[..., m]-X[..., m].mean(-1, keepdims=True))/X[..., m].std(-1, keepdims=True, ddof=1)
    return Z
def closed(n, r, mu, beta):
    """Expected pooled, within, between AUROC under score ~ N(mu_k + beta*y, 1). n sizes, r responders."""
    n=np.array(n); r=np.array(r); s=n-r; W=B=aW=aB=0.
    for i in range(len(n)):
        for j in range(len(n)):
            w = r[i]*s[j]; a = norm.cdf((mu[i]-mu[j]+beta)/np.sqrt(2))
            if i==j: W+=w; aW+=w*a
            else: B+=w; aB+=w*a
    return dict(pooled=(aW+aB)/(W+B), within=aW/W, between=aB/B if B else np.nan, share_between=B/(W+B))
def baseline(n, r):
    n=np.array(n,float); r=np.array(r,float); pi=r/n; s=n-r; num=0
    for i in range(len(n)):
        for j in range(len(n)): num += r[i]*s[j]*(1. if pi[i]>pi[j] else .5 if pi[i]==pi[j] else 0.)
    return num/(r.sum()*s.sum())
