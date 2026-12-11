"""Structure-matched random-signature null on the new strata (20 up minus 10 down, at the sizes present)."""
from pathlib import Path
import numpy as np, pandas as pd, yaml
from scipy.stats import rankdata
ROOT = Path(__file__).resolve().parents[1]; OUT = ROOT/'results'; RAW = ROOT/'data_raw'/'repo'
A = pd.read_csv(OUT/'scores_all_cohorts.csv'); NEW = ['Liu2019','Gide2019_PD1','Gide2019_combo']; M = A[A.main & A.cohort.isin(NEW)].set_index('sample'); y = M.y.astype(int)
liu = pd.read_pickle(OUT/'expr_liu.pkl'); gid = pd.read_pickle(OUT/'expr_gide.pkl')
assert liu.values.sum(axis=1).min() > 9e5 and gid.values.sum(axis=1).min() > 9e5
for e in (liu, gid): e.columns = [str(c).upper() for c in e.columns]
liu = liu.T.groupby(level=0).mean().T; gid = gid.T.groupby(level=0).mean().T
rl = liu.loc[[s for s in liu.index if s in M.index]].rank(axis=1, pct=True, method='average'); rg = gid.loc[[s for s in gid.index if s in M.index]].rank(axis=1, pct=True, method='average')
S = yaml.safe_load(open(RAW/'state_signatures.yml'))['states']; K = yaml.safe_load(open(RAW/'benchmark_signatures.yml'))['states']
ex = {str(g).upper() for v in K.values() for part in ('up','down') for g in (v.get(part) or [])}
genes = sorted((set(rl.columns) & set(rg.columns)) - ex); print('common genes', len(genes))
X = pd.concat([rl[genes], rg[genes]]); X = X.loc[M.index]; V = X.values; col = {g:i for i,g in enumerate(genes)}
strata = [np.where(M.cohort.values == c)[0] for c in NEW]; yy = y.values
def strat(s):
    n = w = 0
    for ix in strata:
        a = yy[ix]; r = rankdata(s[ix]); p = a.sum(); q = len(a)-p; n += r[a==1].sum()-p*(p+1)/2; w += p*q
    return n/w
rng = np.random.default_rng(7); rows = []
for st in S:
    up = [g.upper() for g in S[st]['up']]; dn = [g.upper() for g in (S[st]['down'] or [])]
    u = [col[g] for g in up if g in col]; d = [col[g] for g in dn if g in col]
    obs = strat(M[st+'_score'].values)
    nul = np.empty(1000)
    for b in range(1000):
        k = rng.choice(len(genes), len(u)+len(d), replace=False); s = V[:, k[:len(u)]].mean(1) - (V[:, k[len(u):]].mean(1) if d else 0); nul[b] = strat(s)
    rows.append(dict(state=st, n_up=len(u), n_down=len(d), obs_stratAUROC=obs, null_median=np.median(nul), null_2_5=np.quantile(nul,.025), null_97_5=np.quantile(nul,.975), null_absdev_95=np.quantile(abs(nul-.5),.95), p_two=(np.sum(abs(nul-.5) >= abs(obs-.5))+1)/1001))
T = pd.DataFrame(rows); T['p_bonf6'] = np.minimum(T.p_two*6,1); T.to_csv(OUT/'5_random_null_new_strata.csv', index=False); print(T.round(3).to_string())
