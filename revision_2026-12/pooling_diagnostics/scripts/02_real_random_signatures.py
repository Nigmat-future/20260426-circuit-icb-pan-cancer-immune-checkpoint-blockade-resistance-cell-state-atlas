"""Random signatures (20 up minus 10 down) on real Liu/Gide expression. Labels: permuted within cohort (true null, cohort prevalence kept) and real."""
import numpy as np, pandas as pd, itertools
from pathlib import Path
from common import *
HERE=Path(__file__).resolve().parents[1]; SUP=HERE.parent/'external_validation'/'results'; OUT=HERE/'results'
A=pd.read_csv(SUP/'scores_all_cohorts.csv'); NEW=['Liu2019','Gide2019_PD1','Gide2019_combo']; M=A[A.main&A.cohort.isin(NEW)].set_index('sample')
liu=pd.read_pickle(SUP/'expr_liu.pkl'); gid=pd.read_pickle(SUP/'expr_gide.pkl'); assert liu.values.sum(1).min()>9e5 and gid.values.sum(1).min()>9e5
def rk(e):
    e=e.loc[[s for s in e.index if s in M.index]]; e.columns=[str(c).upper() for c in e.columns]; e=e.T.groupby(level=0).mean().T; return e.rank(axis=1,pct=True)
rl,rg=rk(liu),rk(gid); genes=sorted(set(rl.columns)&set(rg.columns)); X=pd.concat([rl[genes],rg[genes]]).loc[M.index].values; y0=M.y.astype(int).values; co=M.cohort.values
rng=np.random.default_rng(11); B=2000; S=np.empty((B,len(y0)))
for b in range(B):
    k=rng.choice(len(genes),30,replace=False); S[b]=X[:,k[:20]].mean(1)-X[:,k[20:]].mean(1)
smd=[]; rows=[]
for cs in [('Liu2019','Gide2019_PD1'),('Liu2019','Gide2019_combo'),('Gide2019_PD1','Gide2019_combo'),tuple(NEW)]:
    m=np.isin(co,cs); g=pd.factorize(co[m])[0]; y=y0[m]; s=S[:,m]
    n=[int((g==k).sum()) for k in range(len(cs))]; r=[int(y[g==k].sum()) for k in range(len(cs))]
    if len(cs)==2:
        d=(s[:,g==0].mean(1)-s[:,g==1].mean(1))/np.sqrt((s[:,g==0].var(1,ddof=1)+s[:,g==1].var(1,ddof=1))/2); sm=np.median(abs(d))
    else: sm=np.nan
    # permuted labels: 200 independent permutations, 2000 signatures each
    fp=[];fs=[];mx=[];dev=[]
    for _ in range(200):
        yp=y.copy()
        for k in range(len(cs)): yp[g==k]=rng.permutation(yp[g==k])
        a=auc_rows(s,yp); fp.append((p_pooled(s,yp)<.05).mean()); fs.append((p_strat(s,yp,g)<.05).mean()); dev.append(np.mean(np.maximum(a,1-a))); mx.append(np.mean(np.maximum(a,1-a)>=.65))
    rows.append(dict(cohorts=' + '.join(cs),n=str(n),R=str(r),label_baseline=baseline(n,r),median_abs_SMD=sm,null_mean_bestdir=np.mean(dev),null_pr_ge_65=np.mean(mx),FPR_pooled=np.mean(fp),FPR_strat=np.mean(fs),real_sig_pooled=(p_pooled(s,y)<.05).mean(),real_sig_strat=(p_strat(s,y,g)<.05).mean()))
T=pd.DataFrame(rows); T.to_csv(OUT/'5_real_random_signatures.csv',index=False); print(T.round(3).to_string())
# observed cohort shifts for the 13 study signatures between the two original cohorts
O=A[A.main&A.cohort.isin(['GSE78220','GSE91061'])]; cols=[c for c in O if c.endswith('_score')]
a,b=O[O.cohort=='GSE78220'],O[O.cohort=='GSE91061']; d={c.replace('CIRCUIT_','').replace('BENCHMARK_','').replace('_score',''):float((a[c].mean()-b[c].mean())/np.sqrt((a[c].var()+b[c].var())/2)) for c in cols}
print('SMD GSE78220 vs GSE91061',{k:round(v,2) for k,v in d.items()},'median abs',round(float(np.median(np.abs(list(d.values())))),2)); pd.Series(d).to_csv(OUT/'5_smd_original.csv')
# within-cohort-permutation null for the paper's own six-state CV
from sklearn.linear_model import SGDClassifier; from sklearn.preprocessing import StandardScaler; from sklearn.pipeline import make_pipeline; from sklearn.model_selection import RepeatedStratifiedKFold; from sklearn.metrics import roc_auc_score as AU
ST=[c for c in cols if c.startswith('CIRCUIT')]; XX=O[ST].values; yo=O.y.astype(int).values; go=pd.factorize(O.cohort)[0]
mk=lambda: make_pipeline(StandardScaler(),SGDClassifier(loss='log_loss',penalty='elasticnet',l1_ratio=.5,alpha=1e-3,class_weight='balanced',random_state=7,max_iter=2000))
def cv(yy,reps): 
    return np.mean([AU(yy[te],mk().fit(XX[tr],yy[tr]).predict_proba(XX[te])[:,1]) for tr,te in RepeatedStratifiedKFold(n_splits=5,n_repeats=reps,random_state=7).split(XX,yy)])
ob=cv(yo,50); nw=[];ng=[]
for _ in range(300):
    yw=yo.copy()
    for k in (0,1): yw[go==k]=rng.permutation(yw[go==k])
    nw.append(cv(yw,5)); ng.append(cv(rng.permutation(yo),5))
nw,ng=np.array(nw),np.array(ng); print('paper six-state CV',round(ob,3),'| null within-cohort perm: mean',nw.mean().round(3),'q95',np.quantile(nw,.95).round(3),'P',round((np.sum(nw>=ob)+1)/301,3),'| null global perm: mean',ng.mean().round(3),'q95',np.quantile(ng,.95).round(3),'P',round((np.sum(ng>=ob)+1)/301,3))
pd.DataFrame(dict(within=nw,glob=ng)).to_csv(OUT/'6_cv_permutation_null.csv',index=False)
