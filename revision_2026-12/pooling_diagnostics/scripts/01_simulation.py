import numpy as np, pandas as pd, itertools
from pathlib import Path
from common import *
OUT = Path(__file__).resolve().parents[1]/'results'; rng = np.random.default_rng(20261203)
def design(n, r):
    y = np.concatenate([np.r_[np.ones(b,int), np.zeros(a-b,int)] for a,b in zip(n,r)]); g = np.repeat(np.arange(len(n)), n); return y, g
def sim(n, r, mu, beta, B):
    y, g = design(n, r); return np.array(mu)[g] + beta*y + rng.standard_normal((B, len(y))), y, g
# 1 closed form vs MC
chk=[]
for n,r in [((27,49),(15,10)),((100,100),(60,30)),((27,49,118,41,32),(15,10,47,19,21))]:
    for d in (0,1,2.5):
        for beta in (0,.4):
            mu = np.linspace(0,-d,len(n)); X,y,g = sim(n,r,mu,beta,20000); c = closed(n,r,mu,beta)
            chk.append(dict(n=str(n),shift=d,beta=beta,closed=c['pooled'],mc=auc_rows(X,y).mean(),closed_within=c['within'],mc_within=strat_rows(X,y,g).mean()))
chk=pd.DataFrame(chk); chk['absdiff']=(chk.closed-chk.mc).abs(); chk['absdiff_within']=(chk.closed_within-chk.mc_within).abs(); chk.to_csv(OUT/'1_closed_vs_mc.csv',index=False)
print('closed vs MC: max diff pooled',round(float(chk.absdiff.max()),5),'within',round(float(chk.absdiff_within.max()),5),'PASS' if max(chk.absdiff.max(),chk.absdiff_within.max())<.005 else 'FAIL')
# 2 null grid
rows=[]
for label,(n,rs) in {'paper 27/49':((27,49),[(15,10)]),'100/100':((100,100),[(int(50+50*dp),int(50-50*dp)) for dp in (0,.1,.2,.36,.5)])}.items():
    for r in rs:
        for d in (0,.5,1,2,3):
            X,y,g = sim(n,r,(d,0),0,10000); a=auc_rows(X,y); Z=zscore(X,g)
            rows.append(dict(design=label,prev1=r[0]/n[0],prev2=r[1]/n[1],gap=round(r[0]/n[0]-r[1]/n[1],3),shift=d,baseline=baseline(n,r),mean_pooled=a.mean(),q95_bestdir=np.quantile(np.maximum(a,1-a),.95),mean_strat=strat_rows(X,y,g).mean(),FPR_pooled=(p_pooled(X,y)<.05).mean(),FPR_strat=(p_strat(X,y,g)<.05).mean(),FPR_zpooled=(p_pooled(Z,y)<.05).mean()))
G=pd.DataFrame(rows); G.to_csv(OUT/'2_null_grid.csv',index=False); print(G.round(3).to_string())
# 3 true effect: bias and power
rows=[]
for lab,n,r in [('paper',(27,49),(15,10)),('100/100 gap .36',(100,100),(68,32)),('5 strata',(27,49,118,41,32),(15,10,47,19,21))]:
    for beta in (.3,.6):
        for d in (-2,0,2):   # shift of cohort 1 (higher prevalence) in SD; negative = shift against the signal
            mu=np.zeros(len(n)); mu[0]=d; X,y,g=sim(n,r,mu,beta,10000); Z=zscore(X,g); t=norm.cdf(beta/np.sqrt(2))
            rows.append(dict(design=lab,beta=beta,true_auc=t,shift=d,pooled=auc_rows(X,y).mean(),strat=strat_rows(X,y,g).mean(),zpooled=auc_rows(Z,y).mean(),pow_pooled=(p_pooled(X,y)<.05).mean(),pow_strat=(p_strat(X,y,g)<.05).mean(),pow_z=(p_pooled(Z,y)<.05).mean()))
P=pd.DataFrame(rows); P.to_csv(OUT/'3_effect_bias_power.csv',index=False); print(P.round(3).to_string())
# 4 multi-feature CV under the null
from sklearn.linear_model import LogisticRegression; from sklearn.preprocessing import StandardScaler; from sklearn.pipeline import make_pipeline; from sklearn.model_selection import RepeatedStratifiedKFold
from sklearn.metrics import roc_auc_score as A
mk=lambda: make_pipeline(StandardScaler(),LogisticRegression(class_weight='balanced',max_iter=1000))
def strat1(s,y,g): return strat_rows(s[None],y,g)[0]
rows=[]
for lab,n,r in [('paper 27/49',(27,49),(15,10)),('100/100 gap .36',(100,100),(68,32)),('100/100 gap 0',(100,100),(50,50))]:
    y,g=design(n,r)
    for sd in (0,1,2):
        o=[]
        for _ in range(150):
            X=rng.standard_normal((len(y),6))+(rng.normal(0,sd,(len(n),6)))[g]; ps=np.zeros(len(y)); f=[]
            for tr,te in RepeatedStratifiedKFold(n_splits=5,n_repeats=2,random_state=int(rng.integers(1e6))).split(X,y):
                p=mk().fit(X[tr],y[tr]).predict_proba(X[te])[:,1]; f.append(A(y[te],p)); ps[te]+=p
            lo=[A(y[g==k],mk().fit(X[g!=k],y[g!=k]).predict_proba(X[g==k])[:,1]) for k in range(len(n))]
            o.append((np.mean(f),strat1(ps,y,g),np.mean(lo)))
        o=np.array(o); rows.append(dict(design=lab,feature_shift_sd=sd,cv_pooled=o[:,0].mean(),cv_pooled_q95=np.quantile(o[:,0],.95),pr_cv_ge_0_65=(o[:,0]>=.65).mean(),cv_stratified=o[:,1].mean(),loco=o[:,2].mean(),label_baseline=baseline(n,r)))
C=pd.DataFrame(rows); C.to_csv(OUT/'4_cv_null.csv',index=False); print(C.round(3).to_string())
