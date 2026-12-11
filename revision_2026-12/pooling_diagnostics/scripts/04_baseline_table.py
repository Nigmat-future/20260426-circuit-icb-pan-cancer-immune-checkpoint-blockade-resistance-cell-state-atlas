import itertools, pandas as pd, numpy as np
from pathlib import Path
from common import *
OUT=Path(__file__).resolve().parents[1]/'results'
C={'GSE78220':(27,15),'GSE91061':(49,10),'Liu2019':(118,47),'Gide_PD1':(41,19),'Gide_combo':(32,21)}
rows=[]
for k in range(2,6):
    for cs in itertools.combinations(C,k):
        n=[C[c][0] for c in cs]; r=[C[c][1] for c in cs]; e=closed(n,r,[0]*len(cs),0)
        rows.append(dict(k=k,cohorts=' + '.join(cs),N=sum(n),R=sum(r),label_baseline=baseline(n,r),share_between=e['share_between']))
T=pd.DataFrame(rows).sort_values('label_baseline',ascending=False); T.to_csv(OUT/'8_label_baseline_combinations.csv',index=False); print(T.round(3).to_string(index=False))
# exact decomposition check on the paper's scores
A=pd.read_csv(OUT.parents[1]/'external_validation'/'results'/'scores_all_cohorts.csv'); M=A[A.main&A.cohort.isin(['GSE78220','GSE91061'])]
for c in [x for x in M if x.endswith('_score')]:
    y=M.y.astype(int).values; g=pd.factorize(M.cohort)[0]; x=M[c].values
    i,j=np.where(y==1)[0],np.where(y==0)[0]; cmp=(x[i][:,None]>x[j][None,:])+.5*(x[i][:,None]==x[j][None,:]); same=g[i][:,None]==g[j][None,:]
    W,Bt=cmp[same].mean(),cmp[~same].mean(); sh=(~same).mean(); pooled=auc_rows(x[None],y)[0]; assert abs((1-sh)*W+sh*Bt-pooled)<1e-12
print('decomposition identity holds for all 13 signatures; share between =',round(float(sh),3))
# what the pooled AUROC would need: FPR at the realistic shifts actually observed
G=pd.read_csv(OUT/'2_null_grid.csv'); print(G[G.design=='paper 27/49'][['shift','mean_pooled','q95_bestdir','FPR_pooled','FPR_strat']].round(3).to_string(index=False))
