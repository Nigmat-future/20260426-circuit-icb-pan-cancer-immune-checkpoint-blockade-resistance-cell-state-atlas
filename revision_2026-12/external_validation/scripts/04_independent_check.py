"""Independent re-implementation: own scoring (scipy), own AUROC (sklearn), naive permutation. Compared with results/."""
from pathlib import Path
import numpy as np, pandas as pd, yaml
from scipy.stats import rankdata
from sklearn.metrics import roc_auc_score
ROOT = Path(__file__).resolve().parents[1]; RAW = ROOT/'data_raw'; OUT = ROOT/'results'
sigs = {}
for f in ('state_signatures.yml','benchmark_signatures.yml'):
    for k,v in yaml.safe_load(open(RAW/'repo'/f))['states'].items(): sigs[k] = ([g.upper() for g in v['up']], [g.upper() for g in (v.get('down') or [])])
def score(E):
    E = E.copy(); E.columns = [str(c).upper() for c in E.columns]; E = E.T.groupby(level=0).mean().T
    R = pd.DataFrame(np.vstack([rankdata(r)/len(r) for r in E.values]), index=E.index, columns=E.columns); o = {}
    for k,(u,d) in sigs.items():
        u=[g for g in u if g in R]; d=[g for g in d if g in R]; o[k] = R[u].mean(axis=1) - (R[d].mean(axis=1) if d else 0)
    return pd.DataFrame(o)
liu = pd.read_csv(RAW/'liu2019'/'RNA_TPM_matrix.txt', sep='\t', index_col=0); cl = pd.read_csv(RAW/'liu2019'/'Supplemental_Table_1_wAge.tsv', sep='\t', index_col=0)
sl = score(liu); sl['cohort']='Liu2019'; sl['resp']=cl.BR.reindex(sl.index).str.strip(); ctx=[c for c in cl if c.startswith('biopsyContext')][0]; sl=sl[cl[ctx].reindex(sl.index)!=4]
cnt = pd.read_csv(RAW/'gide2019'/'PD1-IPIPD1_counts.txt', sep='\t', index_col=0); cnt.index=cnt.index.str.split('.').str[0]
L = pd.read_csv(RAW/'gide2019'/'ensembl_gene_lengths.tsv', sep='\t'); L = L[(L['Ensembl Canonical']==1)&L['Gene name'].notna()].drop_duplicates('Gene stable ID').set_index('Gene stable ID')
ix = [i for i in cnt.index if i in L.index]; x = cnt.loc[ix].values/ (L.loc[ix,'Transcript length (including UTRs and CDS)'].values[:,None]/1e3); x = x/x.sum(0)*1e6
G = pd.DataFrame(x.T, index=cnt.columns, columns=L.loc[ix,'Gene name'].values); G = G[G.index.str.endswith('_PRE')]; sg = score(G)
rs = {}
for f,p in (('mmc2.xlsx','PD1_'),('mmc3.xlsx','ipiPD1_')):
    t = pd.read_excel(RAW/'gide2019'/f, header=2)
    for a,b in zip(t['Patient no.'], t['Best RECIST response']): rs[f'{p}{int(a)}_PRE'] = str(b).strip()
sg['cohort']=['Gide2019_combo' if i.startswith('ipi') else 'Gide2019_PD1' for i in sg.index]; sg['resp']=[rs[i] for i in sg.index]
D = pd.concat([sl,sg]); D['y']=D.resp.map({'CR':1,'PR':1,'SD':0,'PD':0}); D=D[D.y.notna()]; D['y']=D.y.astype(int); print(D.groupby('cohort').y.agg(['size','sum']).T.to_dict())
a = pd.read_csv(OUT/'scores_all_cohorts.csv').set_index('sample'); dif = max(float((D[k]-a.loc[D.index,k+'_score']).abs().max()) for k in sigs); print('max |score difference| vs repo scorer:', dif)
T = pd.read_csv(OUT/'2_all_signatures.csv').set_index('sig'); worst=0
for k in sigs:
    n=w=0
    for c,g in D.groupby('cohort'):
        u=roc_auc_score(g.y,g[k]); pr=g.y.sum()*(1-g.y).sum(); n+=u*pr; w+=pr; worst=max(worst,abs(u-T.loc[k.replace('CIRCUIT_','').replace('BENCHMARK_',''),c]))
    worst=max(worst,abs(n/w-T.loc[k.replace('CIRCUIT_','').replace('BENCHMARK_',''),'strat_new']))
print('max |AUROC difference|:', worst)
rng=np.random.default_rng(99)
for k in ('CIRCUIT_STATE_01','CIRCUIT_STATE_05','CIRCUIT_STATE_03'):
    def st(yv):
        n=w=0
        for c in D.cohort.unique():
            m=(D.cohort==c).values; u=roc_auc_score(yv[m],D[k].values[m]); p=yv[m].sum()*(m.sum()-yv[m].sum()); n+=u*p; w+=p
        return n/w
    o=st(D.y.values); z=[]
    for _ in range(2000):
        yv=D.y.values.copy()
        for c in D.cohort.unique():
            m=np.where((D.cohort==c).values)[0]; yv[m]=rng.permutation(yv[m])
        z.append(st(yv))
    z=np.array(z); print(k,'strat',round(o,4),'one-sided(low)',round(((z<=o).sum()+1)/2001,4),'two-sided',round(((abs(z-.5)>=abs(o-.5)).sum()+1)/2001,4))
# exploratory: STATE_03 adjusted for purity in Liu (logistic, z-scored)
import statsmodels.api as sm
q=D[D.cohort=='Liu2019'].join(cl.purity)
for k in ('CIRCUIT_STATE_01','CIRCUIT_STATE_03'):
    Xx=q[[k,'purity']].apply(lambda v:(v-v.mean())/v.std()); f=sm.Logit(q.y,sm.add_constant(Xx)).fit(disp=0); print('Liu adj purity',k,'OR/SD',round(float(np.exp(f.params[k])),2),'P',round(float(f.pvalues[k]),4),'| rho purity',round(q[k].corr(q.purity,method='spearman'),2))
