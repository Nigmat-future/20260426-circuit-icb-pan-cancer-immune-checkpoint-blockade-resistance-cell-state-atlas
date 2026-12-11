"""Score Liu 2019 and Gide 2019 with the frozen signatures. Writes results/scores_all_cohorts.csv"""
import importlib.util, sys
from pathlib import Path
import numpy as np, pandas as pd
ROOT = Path(__file__).resolve().parents[1]; RAW = ROOT/'data_raw'; OUT = ROOT/'results'
spec = importlib.util.spec_from_file_location('sig', RAW/'repo'/'signature.py')
sig = importlib.util.module_from_spec(spec); sys.modules['sig'] = sig; spec.loader.exec_module(sig)
S = sig.load_signatures(RAW/'repo'/'state_signatures.yml'); K = sig.load_signatures(RAW/'repo'/'benchmark_signatures.yml')
ALL = {**S, **K}
R = {'CR','PR','PRCR','Complete Response','Partial Response'}; NR = {'PD','SD','Progressive Disease','Stable Disease'}
def lab(x):
    x = str(x).strip()
    return 1 if x in R else 0 if x in NR else np.nan

# original cohorts: scores as published in the repository
d = pd.read_csv(RAW/'repo'/'melanoma_all_scores.tsv', sep='\t'); d = d[d.validation_split == 'melanoma']
cols = [f'{k}_score' for k in ALL]
old = d[['sample','cohort_id','response_original'] + cols].rename(columns={'cohort_id':'cohort','response_original':'response'})

# Liu 2019
t = pd.read_csv(RAW/'liu2019'/'Supplemental_Table_1_wAge.tsv', sep='\t').set_index('Sample ID')
e = pd.read_csv(RAW/'liu2019'/'RNA_TPM_matrix.txt', sep='\t', index_col=0)
assert e.index.is_unique and set(e.index) <= set(t.index)
print('Liu', e.shape, 'max', float(np.nanmax(e.values)), 'row sums', e.sum(axis=1).describe()[['min','50%','max']].round(0).tolist())
ls = sig.rank_state_scores(e.rename_axis('sample').reset_index(), ALL)
ls['cohort'] = 'Liu2019'; ls['response'] = t.loc[ls['sample'],'BR'].values
ctx = [c for c in t.columns if c.startswith('biopsyContext')][0]
for a,b in [('biopsyContext',ctx),('priorCTLA4','priorCTLA4'),('purity','purity')]: ls[a] = t.loc[ls['sample'],b].values

# Gide 2019: counts -> TPM with Ensembl canonical transcript length
g = pd.read_csv(RAW/'gide2019'/'PD1-IPIPD1_counts.txt', sep='\t', index_col=0)
g.index = g.index.str.replace(r'\.\d+$','',regex=True)
L = pd.read_csv(RAW/'gide2019'/'ensembl_gene_lengths.tsv', sep='\t')
L.columns = ['id','gene','len','canon']; L = L[(L.canon == 1) & L.gene.notna()].drop_duplicates('id').set_index('id')
print('Gide genes', g.shape, 'mapped', int(g.index.isin(L.index).sum()), 'dup ids', int(g.index.duplicated().sum()))
g = g[g.index.isin(L.index)]; rpk = g.values.astype(float)/(L.loc[g.index,'len'].values[:,None]/1000.0); tpm = pd.DataFrame(rpk/rpk.sum(axis=0)*1e6, index=g.index, columns=g.columns)
assert np.allclose(tpm.values.sum(axis=0), 1e6) and (tpm.values.max(axis=0) > 100).all()
def collapse(m):
    m = m.copy(); m.insert(0,'gene', L.loc[m.index,'gene'].values); return m.groupby('gene').mean().T
tpm_s, cnt_s = collapse(tpm), collapse(g)
assert tpm_s.values.sum(axis=1).min() > 9e5 and not tpm_s.isna().any().any()
c1 = pd.read_excel(RAW/'gide2019'/'mmc2.xlsx', header=2); c2 = pd.read_excel(RAW/'gide2019'/'mmc3.xlsx', header=2)
resp = {f"PD1_{int(n)}":r for n,r in zip(c1['Patient no.'], c1['Best RECIST response'])}
resp.update({f"ipiPD1_{int(n)}":r for n,r in zip(c2['Patient no.'], c2['Best RECIST response'])})
rna = {f"PD1_{int(n)}":r for n,r in zip(c1['Patient no.'], c1['RNA Sequencing'])}; rna.update({f"ipiPD1_{int(n)}":r for n,r in zip(c2['Patient no.'], c2['RNA Sequencing'])})
def gide(m, tag):
    m = m[m.index.str.endswith('_PRE')]; x = sig.rank_state_scores(m.rename_axis('sample').reset_index(), ALL)
    p = x['sample'].str.replace('_PRE','',regex=False)
    x['cohort'] = np.where(p.str.startswith('ipi'),'Gide2019_combo','Gide2019_PD1'); x['response'] = p.map(resp); x['scale'] = tag
    bad = [(i, rna.get(i)) for i in p if 'PRE' not in str(rna.get(i))]
    print(tag, 'PRE samples', len(x), 'unmatched response', int(x.response.isna().sum()), 'table disagrees on PRE RNA:', bad)
    return x
gs = gide(tpm_s,'tpm'); gc = gide(cnt_s,'counts'); gc.to_csv(OUT/'scores_gide_counts_sensitivity.csv', index=False)
new = pd.concat([ls, gs], ignore_index=True)
miss = new.groupby('cohort')[[c for c in new if c.endswith('_missing_fraction')]].first().T.round(2); print(miss.to_string())
keep = ['sample','cohort','response','biopsyContext','priorCTLA4','purity'] + cols
a = pd.concat([old, new[keep]], ignore_index=True); a['y'] = a.response.map(lab)
a['main'] = a.y.notna() & ~(a.biopsyContext == 4)
assert (a[a.main].groupby('cohort')[cols].std() > 1e-6).all().all(), 'constant scores'
a.to_csv(OUT/'scores_all_cohorts.csv', index=False)
print(a.groupby(['cohort','response'], dropna=False).size().unstack(fill_value=0).to_string())
print(a[a.main].groupby('cohort').y.agg(n='size', R='sum').to_string())
assert e.values.sum(axis=1).min() > 9e5
e.to_pickle(OUT/'expr_liu.pkl'); tpm_s[tpm_s.index.str.endswith('_PRE')].to_pickle(OUT/'expr_gide.pkl')
