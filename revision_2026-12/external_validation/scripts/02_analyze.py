"""Pre-specified analysis (see 00_analysis_plan.md)."""
from pathlib import Path
import numpy as np, pandas as pd, warnings; warnings.filterwarnings('ignore')
from scipy.stats import rankdata, norm
from sklearn.metrics import roc_auc_score as auc
from sklearn.linear_model import SGDClassifier
from sklearn.preprocessing import StandardScaler
from sklearn.pipeline import make_pipeline
from sklearn.model_selection import RepeatedStratifiedKFold
OUT = Path(__file__).resolve().parents[1]/'results'
A = pd.read_csv(OUT/'scores_all_cohorts.csv')
COLS = [c for c in A if c.endswith('_score')]; ST = [c for c in COLS if c.startswith('CIRCUIT')]; BM = [c for c in COLS if c.startswith('BENCH')]
NEW = ['Liu2019','Gide2019_PD1','Gide2019_combo']; OLD = ['GSE78220','GSE91061']; ALLC = OLD + NEW
short = lambda c: c.replace('CIRCUIT_','').replace('BENCHMARK_','').replace('_score','')

def ranks(d, c): return [(g.y.values.astype(int), rankdata(g[c].values)) for _, g in d.groupby('cohort')]
def strat_from(rk, ys=None):
    n = w = 0
    for i,(y,r) in enumerate(rk):
        y = y if ys is None else ys[i]; p = y.sum(); q = len(y)-p
        n += r[y==1].sum() - p*(p+1)/2; w += p*q
    return n/w
def perm(d, c, B=10000, seed=7):
    rk = ranks(d, c); obs = strat_from(rk); rng = np.random.default_rng(seed); num = np.zeros(B); W = 0
    for y, r in rk:
        p = y.sum(); q = len(y)-p; W += p*q
        idx = np.argsort(rng.random((B, len(y))), axis=1)[:, :p]
        num += r[idx].sum(axis=1) - p*(p+1)/2
    nul = num/W
    return obs, (np.sum(nul <= obs)+1)/(B+1), (np.sum(np.abs(nul-.5) >= abs(obs-.5)-1e-12)+1)/(B+1)
def delong(y, s):
    x1, x0 = s[y==1], s[y==0]; m, n = len(x1), len(x0)
    t = rankdata(np.r_[x1,x0]); a = (t[:m].sum()-m*(m+1)/2)/(m*n)
    v10 = (t[:m]-rankdata(x1))/n; v01 = 1-(t[m:]-rankdata(x0))/m
    return a, v10.var(ddof=1)/m + v01.var(ddof=1)/n
def holm(p):
    p = np.asarray(p); o = np.argsort(p); out = np.empty(len(p)); run = 0
    for k,i in enumerate(o): run = max(run, (len(p)-k)*p[i]); out[i] = min(run,1)
    return out
def bh(p):
    p = np.asarray(p); o = np.argsort(p); m=len(p); q = p[o]*m/np.arange(1,m+1); q = np.minimum.accumulate(q[::-1])[::-1]; out = np.empty(m); out[o]=np.minimum(q,1); return out
def meta(a, v):
    w = 1/v; f = (w*a).sum()/w.sum(); Q = (w*(a-f)**2).sum(); k=len(a); C = w.sum()-(w**2).sum()/w.sum(); t2 = max((Q-(k-1))/C,0)
    w = 1/(v+t2); m = (w*a).sum()/w.sum(); se = w.sum()**-.5; return m, m-1.96*se, m+1.96*se, max(0,(Q-(k-1))/Q) if Q>0 else 0

assert (A[A.main].groupby('cohort')[COLS].std() > 1e-6).all().all()
M = A[A.main].copy(); M['y'] = M.y.astype(int)
print('N', M.groupby('cohort').y.agg(['size','sum']).loc[ALLC].T.to_dict())
# 1 primary
P = []
for c in ['CIRCUIT_STATE_01_score','CIRCUIT_STATE_05_score']:
    o, p1, p2 = perm(M[M.cohort.isin(NEW)], c); per = {k: auc(g.y, g[c]) for k,g in M[M.cohort.isin(NEW)].groupby('cohort')}
    P.append(dict(sig=short(c), strat_auroc_R=o, p_one=p1, p_two=p2, n_dir_ok=sum(v<.5 for v in per.values()), **per))
P = pd.DataFrame(P); P['holm_p'] = holm(P.p_one); P['confirmed'] = (P.holm_p<.05)&(P.n_dir_ok>=2); P.to_csv(OUT/'1_primary.csv', index=False); print('\nPRIMARY (new strata only)\n', P.round(4).to_string())
# 2 per-cohort + stratified + meta
rows=[]; per=[]
for c in COLS:
    r = {'sig':short(c)}; aa=[]; vv=[]
    for k in ALLC:
        g = M[M.cohort==k]; a,v = delong(g.y.values, g[c].values); aa.append(a); vv.append(v); r[k]=a
        per.append(dict(sig=short(c), cohort=k, n=len(g), R=int(g.y.sum()), auroc_R=a, lo=max(0,a-1.96*v**.5), hi=min(1,a+1.96*v**.5)))
    r['strat_5'],_,r['p5_two'] = perm(M, c); r['strat_new'],_,r['pnew_two'] = perm(M[M.cohort.isin(NEW)], c); r['strat_old'],_,r['pold_two'] = perm(M[M.cohort.isin(OLD)], c)
    r['meta'],r['meta_lo'],r['meta_hi'],r['I2'] = meta(np.array(aa),np.array(vv)); rows.append(r)
T = pd.DataFrame(rows); T['q5']=bh(T.p5_two); T['q_new']=bh(T.pnew_two); T.to_csv(OUT/'2_all_signatures.csv',index=False); pd.DataFrame(per).to_csv(OUT/'2_per_cohort_delong.csv',index=False)
print('\nALL SIGNATURES (AUROC, responder = positive; <0.5 means higher in NR)\n', T.round(3).to_string())
# 3 confounding
def confound(d, name):
    rate = d.groupby('cohort').y.transform('mean'); out=[dict(set=name, sig='cohort label only', pooled=auc(d.y, rate), strat=.5)]
    for c in COLS: out.append(dict(set=name, sig=short(c), pooled=auc(d.y,d[c]), strat=strat_from(ranks(d,c))))
    return out
C = pd.DataFrame(confound(M[M.cohort.isin(OLD)],'2 original')+confound(M,'5 strata')); C.to_csv(OUT/'3_confounding.csv',index=False); print('\nCONFOUNDING\n', C.pivot(index='sig',columns='set',values=['pooled','strat']).round(3).to_string())
# 4 CV and leave-one-cohort-out
def mk(): return make_pipeline(StandardScaler(), SGDClassifier(loss='log_loss',penalty='elasticnet',l1_ratio=.5,alpha=1e-3,class_weight='balanced',random_state=7,max_iter=2000))
Z = M.copy(); Z[COLS] = M.groupby('cohort')[COLS].transform(lambda v:(v-v.mean())/v.std())
L=[]
for nm,F in [('6 states',ST),('7 benchmarks',BM)]:
    for tag,D in [('raw',M),('within-cohort z',Z)]:
        for k in ALLC:
            tr,te = D[D.cohort!=k], D[D.cohort==k]; pr = mk().fit(tr[F].values,tr.y).predict_proba(te[F].values)[:,1]; L.append(dict(model=nm,scale=tag,heldout=k,auroc=auc(te.y,pr)))
L = pd.DataFrame(L); L.to_csv(OUT/'4_loco.csv',index=False); pv=L.pivot(index=['model','scale'],columns='heldout',values='auroc')[ALLC]; pv['mean']=pv.mean(axis=1); print('\nLOCO, 5 strata\n', pv.round(3).to_string())
def cv(D, F, cohortcol=False):
    X = pd.get_dummies(D.cohort).values.astype(float) if cohortcol else D[F].values; y=D.y.values; f=[]
    for tr,te in RepeatedStratifiedKFold(n_splits=5,n_repeats=50,random_state=7).split(X,y): f.append(auc(y[te], mk().fit(X[tr],y[tr]).predict_proba(X[te])[:,1]))
    r=np.array(f).reshape(50,5).mean(1); return r.mean(), np.quantile(r,.025), np.quantile(r,.975)
V=[]
for nm,cs in [('2 original',OLD),('5 strata',ALLC)]:
    D=M[M.cohort.isin(cs)]; Dz=Z[Z.cohort.isin(cs)]
    for lb,a in [('6 states raw (paper)',cv(D,ST)),('cohort label only',cv(D,None,True)),('6 states within-cohort z',cv(Dz,ST)),('7 benchmarks raw',cv(D,BM)),('7 benchmarks within-cohort z',cv(Dz,BM))]: V.append(dict(set=nm,model=lb,auroc=a[0],lo=a[1],hi=a[2]))
V=pd.DataFrame(V); V.to_csv(OUT/'4_cv.csv',index=False); print('\nREPEATED CV 5x50\n', V.round(3).to_string())
# 6 sensitivity
S=[]
def add(name, d):
    d=d.copy(); d['y']=d.y.astype(int)
    for c in ['CIRCUIT_STATE_01_score','CIRCUIT_STATE_05_score','BENCHMARK_IFNG_ANTIGEN_PRESENTATION_score','BENCHMARK_TCELL_INFLAMED_GEP_score']:
        o,p1,p2=perm(d,c); S.append(dict(setting=name,n=len(d),R=int(d.y.sum()),sig=short(c),strat=o,p_two=p2))
N=M[M.cohort.isin(NEW)]; add('new strata, main',N)
add('new strata, SD removed', N[~N.response.str.strip().isin(['SD'])])
x=A[A.cohort.isin(NEW)&~(A.biopsyContext==4)].copy(); x.loc[x.response=='MR','y']=0; add('Liu MR counted as NR', x[x.y.notna()])
add('new strata, without ipiPD1_38', N[N['sample']!='ipiPD1_38_PRE'])
add('Liu only, ipi-naive', M[(M.cohort=='Liu2019')&(M.priorCTLA4==0)]); add('Liu only, prior ipi', M[(M.cohort=='Liu2019')&(M.priorCTLA4==1)]); add('Liu only, pre-PD1 biopsy (context 3)', M[(M.cohort=='Liu2019')&(M.biopsyContext==3)])
gc=pd.read_csv(OUT/'scores_gide_counts_sensitivity.csv'); gc['y']=gc.response.str.strip().map(lambda r:1 if r in('CR','PR') else 0 if r in('PD','SD') else np.nan); add('Gide raw counts', gc[gc.y.notna()]); add('Gide TPM', M[M.cohort.isin(NEW[1:])])
S=pd.DataFrame(S); S.to_csv(OUT/'6_sensitivity.csv',index=False); print('\nSENSITIVITY\n', S.round(3).to_string())
l=M[M.cohort=='Liu2019']; pu=pd.DataFrame([dict(sig=short(c),rho=l[c].corr(l.purity,method='spearman')) for c in COLS]); pu.to_csv(OUT/'6_liu_purity.csv',index=False); print('\nLIU purity rho\n', pu.round(2).to_string(), '\npurity AUROC', round(auc(l.y,l.purity),3))
