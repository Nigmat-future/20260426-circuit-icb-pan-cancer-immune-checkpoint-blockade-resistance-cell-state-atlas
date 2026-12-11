import pandas as pd, numpy as np, io, subprocess, warnings; warnings.filterwarnings('ignore')
from scipy.stats import rankdata
B="https://raw.githubusercontent.com/Nigmat-future/20260426-circuit-icb-pan-cancer-immune-checkpoint-blockade-resistance-cell-state-atlas/d59b20d2312e3c39b39104c191257469fd127117/results/tables/melanoma_only/"
get=lambda f: pd.read_csv(io.StringIO(subprocess.run(['curl','-s',B+f],capture_output=True).stdout.decode('utf8')),sep='\t')
a=get('melanoma_nmf_activity.tsv'); m=get('melanoma_pseudobulk_metadata.tsv')[['sample','dataset']].drop_duplicates('sample')
if 'dataset' in a: a=a.drop(columns='dataset')
a=a.merge(m,on='sample'); act=[c for c in a if c.endswith('_activity')]; print(a.shape, a.dataset.value_counts().to_dict())
for c in act:
    x=a[c]; gm=x.mean(); ssb=sum(len(g)*(g.mean()-gm)**2 for _,g in x.groupby(a.dataset)); print(c[8:16],'eta2 by dataset',round(ssb/((x-gm)**2).sum(),2),a.groupby('dataset')[c].mean().round(3).to_dict())
print(pd.crosstab(a.dataset, a[act].idxmax(axis=1).str[8:16]).to_string())
# permutation null for eta2
rng=np.random.default_rng(1)
for c in act:
    x=a[c].values; e=lambda d: sum((d==k).sum()*(x[d==k].mean()-x.mean())**2 for k in np.unique(d))/((x-x.mean())**2).sum(); o=e(a.dataset.values); print(c[8:16],'perm P',round((sum(e(rng.permutation(a.dataset.values))>=o for _ in range(2000))+1)/2001,4),end=' | ')
print()
s=pd.read_csv('results/scores_all_cohorts.csv'); cols=[c for c in s if c.endswith('_score')]
for k,g in s[s.cohort.isin(['Liu2019','Gide2019_PD1','Gide2019_combo'])].groupby('cohort'):
    print(k, 'STATE_03 rho', {c.replace('BENCHMARK_','').replace('CIRCUIT_','').replace('_score','')[:14]:round(g['CIRCUIT_STATE_03_score'].corr(g[c],method='spearman'),2) for c in cols if 'STATE_03' not in c})
# pooled AUROC decomposition, original cohorts
M=s[s.main&s.cohort.isin(['GSE78220','GSE91061'])]
for c in ['CIRCUIT_STATE_01_score','CIRCUIT_STATE_05_score','BENCHMARK_HOUSEKEEPING_CONTROL_score','BENCHMARK_IFNG_ANTIGEN_PRESENTATION_score']:
    W=w=Bt=b=0
    for _,r in M[M.y==1].iterrows():
        d=M[M.y==0]; v=(r[c]>d[c]).astype(float)+.5*(r[c]==d[c]); i=(d.cohort==r.cohort).values; W+=v[i].sum(); w+=i.sum(); Bt+=v[~i].sum(); b+=(~i).sum()
    print(c[:28],'within',round(W/w,3),'between',round(Bt/b,3),'pooled',round((W+Bt)/(w+b),3),'share between',round(b/(w+b),2))
