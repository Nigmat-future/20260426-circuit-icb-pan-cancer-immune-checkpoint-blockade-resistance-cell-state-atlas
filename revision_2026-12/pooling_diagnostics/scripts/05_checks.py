import numpy as np, pandas as pd, warnings; warnings.filterwarnings('ignore')
from pathlib import Path
from scipy.stats import mannwhitneyu, norm
from sklearn.metrics import roc_auc_score as AU
from joblib import Parallel, delayed
from common import *
OUT=Path(__file__).resolve().parents[1]/'results'
# A. independent re-implementation of the null grid (scipy MWU, loop AUROC)
rng=np.random.default_rng(5); n=(27,49); r=(15,10); y=np.r_[np.ones(15),np.zeros(12),np.ones(10),np.zeros(39)].astype(int); g=np.r_[np.zeros(27),np.ones(49)].astype(int)
for d in (1,2):
    R=2000; pp=ps=0; m=[]
    for _ in range(R):
        x=rng.standard_normal(76)+np.where(g==0,d,0.); m.append(AU(y,x)); pp+=mannwhitneyu(x[y==1],x[y==0],method='asymptotic',use_continuity=False).pvalue<.05
        num=w=v=0
        for k in (0,1):
            a,b=x[(g==k)&(y==1)],x[(g==k)&(y==0)]; num+=mannwhitneyu(a,b).statistic; w+=len(a)*len(b); v+=len(a)*len(b)*(len(a)+len(b)+1)/12
        ps+=2*norm.sf(abs((num/w-.5)/(v**.5/w)))<.05
    print('independent: shift',d,'mean pooled',round(np.mean(m),3),'FPR pooled',round(pp/R,3),'FPR strat',round(ps/R,3))
# B. six-state CV permutation null, matched repeats
from sklearn.linear_model import SGDClassifier; from sklearn.preprocessing import StandardScaler; from sklearn.pipeline import make_pipeline; from sklearn.model_selection import RepeatedStratifiedKFold
A=pd.read_csv(OUT.parents[1]/'external_validation'/'results'/'scores_all_cohorts.csv'); O=A[A.main&A.cohort.isin(['GSE78220','GSE91061'])]; ST=[c for c in O if c.startswith('CIRCUIT')and c.endswith('_score')]
X=O[ST].values; yo=O.y.astype(int).values; go=pd.factorize(O.cohort)[0]
def cv(yy,reps):
    mk=make_pipeline(StandardScaler(),SGDClassifier(loss='log_loss',penalty='elasticnet',l1_ratio=.5,alpha=1e-3,class_weight='balanced',random_state=7,max_iter=2000))
    f=[]; s=[]
    for tr,te in RepeatedStratifiedKFold(n_splits=5,n_repeats=reps,random_state=7).split(X,yy):
        p=mk.fit(X[tr],yy[tr]).predict_proba(X[te])[:,1]; f.append(AU(yy[te],p))
    return np.mean(f)
def one(seed,kind):
    q=np.random.default_rng(seed); yy=yo.copy()
    if kind=='w':
        for k in (0,1): yy[go==k]=q.permutation(yy[go==k])
    else: yy=q.permutation(yy)
    return cv(yy,20)
ob=cv(yo,20); nw=np.array(Parallel(n_jobs=8)(delayed(one)(1000+i,'w') for i in range(1000))); ng=np.array(Parallel(n_jobs=8)(delayed(one)(5000+i,'g') for i in range(1000)))
se=lambda p: round((p*(1-p)/1000)**.5,3); pw=(np.sum(nw>=ob)+1)/1001; pg=(np.sum(ng>=ob)+1)/1001
print('six-state CV (20 repeats) observed',round(ob,3),'| within-cohort perm null mean',round(nw.mean(),3),'q95',round(np.quantile(nw,.95),3),'P',round(pw,3),'+-',se(pw),'| global perm null mean',round(ng.mean(),3),'P',round(pg,3))
pd.DataFrame(dict(within=nw,glob=ng)).to_csv(OUT/'6_cv_permutation_null.csv',index=False)
