"""Decided before running: statistic = the paper's own (50x5-fold repeated stratified CV mean AUROC); null = same 50 repeats, labels permuted within cohort. 1000 permutations."""
import numpy as np, pandas as pd, warnings; warnings.filterwarnings('ignore')
from pathlib import Path
from joblib import Parallel, delayed
from sklearn.metrics import roc_auc_score as AU
from sklearn.linear_model import SGDClassifier
from sklearn.preprocessing import StandardScaler
from sklearn.pipeline import make_pipeline
from sklearn.model_selection import RepeatedStratifiedKFold
OUT=Path(__file__).resolve().parents[1]/'results'
A=pd.read_csv(OUT.parents[1]/'external_validation'/'results'/'scores_all_cohorts.csv'); O=A[A.main&A.cohort.isin(['GSE78220','GSE91061'])]; ST=[c for c in O if c.startswith('CIRCUIT')and c.endswith('_score')]
X=O[ST].values; yo=O.y.astype(int).values; go=pd.factorize(O.cohort)[0]
def cv(yy,reps=50):
    return np.mean([AU(yy[te],make_pipeline(StandardScaler(),SGDClassifier(loss='log_loss',penalty='elasticnet',l1_ratio=.5,alpha=1e-3,class_weight='balanced',random_state=7,max_iter=2000)).fit(X[tr],yy[tr]).predict_proba(X[te])[:,1]) for tr,te in RepeatedStratifiedKFold(n_splits=5,n_repeats=reps,random_state=7).split(X,yy)])
def one(seed):
    q=np.random.default_rng(seed); yy=yo.copy()
    for k in (0,1): yy[go==k]=q.permutation(yy[go==k])
    return cv(yy)
ob=cv(yo); B=1000; nw=np.array(Parallel(n_jobs=8)(delayed(one)(20000+i) for i in range(B)))
p=(np.sum(nw>=ob)+1)/(B+1)
print('matched 50-repeat null: observed',round(ob,4),'null mean',round(nw.mean(),3),'sd',round(nw.std(),3),'q95',round(np.quantile(nw,.95),3),'P',round(p,4),'MC se',round((p*(1-p)/B)**.5,4))
pd.DataFrame(dict(within50=nw)).to_csv(OUT/'9_perm_null_matched50.csv',index=False)
