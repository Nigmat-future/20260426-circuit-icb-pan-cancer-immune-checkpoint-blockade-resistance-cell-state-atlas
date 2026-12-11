"""Compute structure-matched 20-up-minus-10-down random nulls on original (n=76) and external (n=191) cohorts,
original-cohort pooling FPR, scRNA dataset alignment, and within/between AUROC decomposition."""
from __future__ import annotations

import importlib.util
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import yaml
from scipy.stats import rankdata

BASE_DIR = Path(__file__).resolve().parents[1]
PROJECT_ROOT = BASE_DIR.parent
SUP_DIR = PROJECT_ROOT / "external_validation"
CONF_DIR = PROJECT_ROOT / "pooling_diagnostics"
RAW_DIR = BASE_DIR / "data_raw"
RES_DIR = BASE_DIR / "results"

sys.path.insert(0, str(CONF_DIR / "scripts"))
from common import auc_rows, baseline, p_pooled, p_strat, strat_rows  # noqa: E402


def load_signature_module():
    spec = importlib.util.spec_from_file_location("sig", SUP_DIR / "data_raw" / "repo" / "signature.py")
    mod = importlib.util.module_from_spec(spec)
    sys.modules["sig"] = mod
    assert spec.loader is not None
    spec.loader.exec_module(mod)
    return mod


def auc_vec_exact(scores: np.ndarray, y: np.ndarray) -> np.ndarray:
    """Fast exact Mann-Whitney AUROC for matrix scores (B x N) against binary y (N,)."""
    p = int(y.sum())
    q = len(y) - p
    rk = rankdata(scores, axis=1)
    return (rk[:, y == 1].sum(axis=1) - p * (p + 1) / 2.0) / (p * q)


def strat_auc_vec_exact(scores: np.ndarray, y: np.ndarray, strata_idx: list[np.ndarray]) -> np.ndarray:
    """Fast exact stratified within-cohort AUROC weighted by responder-nonresponder pairs."""
    num = np.zeros(scores.shape[0], dtype=float)
    denom = 0.0
    for idx in strata_idx:
        yk = y[idx]
        p = int(yk.sum())
        q = len(yk) - p
        rk = rankdata(scores[:, idx], axis=1)
        num += rk[:, yk == 1].sum(axis=1) - p * (p + 1) / 2.0
        denom += p * q
    return num / denom


def run_null_draws(
    V: np.ndarray,
    n_genes: int,
    n_up: int,
    n_down: int,
    y: np.ndarray,
    strata_idx: list[np.ndarray],
    B: int,
    seed: int,
    cohort0_mask: np.ndarray | None = None,
    cohort1_mask: np.ndarray | None = None,
) -> dict[str, np.ndarray]:
    rng = np.random.default_rng(seed)
    n_tot = n_up + n_down
    scores = np.empty((B, V.shape[0]), dtype=float)
    for b in range(B):
        idx = rng.choice(n_genes, size=n_tot, replace=False)
        up_mean = V[:, idx[:n_up]].mean(axis=1)
        if n_down > 0:
            dn_mean = V[:, idx[n_up:]].mean(axis=1)
            scores[b] = up_mean - dn_mean
        else:
            scores[b] = up_mean

    auc_p_r = auc_vec_exact(scores, y)
    auc_p_best = np.maximum(auc_p_r, 1.0 - auc_p_r)
    auc_s_r = strat_auc_vec_exact(scores, y, strata_idx)
    out: dict[str, np.ndarray] = {
        "pooled_R": auc_p_r,
        "pooled_best": auc_p_best,
        "strat_R": auc_s_r,
    }
    if cohort0_mask is not None and cohort1_mask is not None:
        m0 = scores[:, cohort0_mask].mean(axis=1)
        m1 = scores[:, cohort1_mask].mean(axis=1)
        v0 = scores[:, cohort0_mask].var(axis=1, ddof=1)
        v1 = scores[:, cohort1_mask].var(axis=1, ddof=1)
        out["smd"] = (m0 - m1) / np.sqrt((v0 + v1) / 2.0)
    return out


def main() -> None:
    sig_mod = load_signature_module()
    scores_all = pd.read_csv(SUP_DIR / "results" / "scores_all_cohorts.csv")
    S = yaml.safe_load((SUP_DIR / "data_raw" / "repo" / "state_signatures.yml").open("r", encoding="utf-8"))["states"]
    K = yaml.safe_load((SUP_DIR / "data_raw" / "repo" / "benchmark_signatures.yml").open("r", encoding="utf-8"))["states"]
    excluded_bench = {str(g).strip().upper() for v in K.values() for part in ("up", "down") for g in (v.get(part) or [])}

    # ── 1. Original 2 cohorts (GSE78220 + GSE91061, n=76) ──
    orig = scores_all[scores_all["main"] & scores_all["cohort"].isin(["GSE78220", "GSE91061"])].copy()
    orig = orig.set_index("sample")
    e78 = pd.read_pickle(RES_DIR / "expr_gse78220.pkl")
    e91 = pd.read_pickle(RES_DIR / "expr_gse91061.pkl")
    # Prepare rank matrices within each cohort's full gene universe (exact match with signature.py)
    rk78 = e78.rank(axis=1, pct=True, method="average")
    rk91 = e91.rank(axis=1, pct=True, method="average")

    # Verify rank parity against signature._percentile_ranks_for_genes
    state_genes_78 = [g for g in S["CIRCUIT_STATE_01"]["up"] if g in e78.columns]
    rk_sig = sig_mod._percentile_ranks_for_genes(e78, state_genes_78)
    max_rk_diff = float(np.max(np.abs(rk78[state_genes_78].values - rk_sig.values)))
    print(f"Rank-universe parity check (pandas vs signature.py): max_abs_diff = {max_rk_diff:.3e}")
    assert max_rk_diff < 1e-12

    common_orig = sorted((set(rk78.columns) & set(rk91.columns)) - excluded_bench)
    union_orig_raw = sorted((set(rk78.columns) | set(rk91.columns)) - excluded_bench)
    print(f"Original cohorts gene universe: common={len(common_orig)}, union={len(union_orig_raw)}")

    X_common = pd.concat([rk78[common_orig], rk91[common_orig]], axis=0).loc[orig.index]
    V_common = X_common.to_numpy(dtype=float)
    y_orig = orig["y"].astype(int).to_numpy()
    co_orig = orig["cohort"].to_numpy()
    strata_orig = [np.where(co_orig == c)[0] for c in ["GSE78220", "GSE91061"]]
    m78 = co_orig == "GSE78220"
    m91 = co_orig == "GSE91061"

    # Also build union matrix with column mean/sample imputation (like publish_validation.py) for legacy 30-up comparison
    X_union = pd.concat([rk78, rk91], axis=0).loc[orig.index, union_orig_raw]
    # Keep genes with >= 25 non-NA or handle NaNs via nanmean when drawing legacy 30-up
    V_union = X_union.to_numpy(dtype=float)

    B = 5000
    orig_rows = []
    orig_arrays: dict[str, np.ndarray] = {}

    # Compute observed stats for each state
    obs_orig = {}
    for st in S:
        sc = orig[f"{st}_score"].to_numpy()
        pR = float(auc_vec_exact(sc[None, :], y_orig)[0])
        pBest = max(pR, 1.0 - pR)
        sR = float(strat_auc_vec_exact(sc[None, :], y_orig, strata_orig)[0])
        obs_orig[st] = (pR, pBest, sR)

    # (a) State-specific structure-matched (n_up_present - n_down_present in common genes)
    common_set = set(common_orig)
    for idx_i, st in enumerate(S):
        up_list = [g.upper() for g in S[st]["up"]]
        dn_list = [g.upper() for g in (S[st]["down"] or [])]
        n_up_c = sum(g in common_set for g in up_list)
        n_dn_c = sum(g in common_set for g in dn_list)
        res = run_null_draws(
            V_common, len(common_orig), n_up_c, n_dn_c,
            y_orig, strata_orig, B=B, seed=20261211 + idx_i,
            cohort0_mask=m78, cohort1_mask=m91,
        )
        if st in ("CIRCUIT_STATE_01", "CIRCUIT_STATE_05", "CIRCUIT_STATE_03"):
            for k_arr, arr in res.items():
                orig_arrays[f"matched_{st}_{k_arr}"] = arr
        pR, pBest, sR = obs_orig[st]
        orig_rows.append({
            "null_type": "matched_state_size_common",
            "state": st,
            "n_up": n_up_c,
            "n_down": n_dn_c,
            "obs_pooled_R": pR,
            "obs_pooled_best": pBest,
            "obs_strat_R": sR,
            "null_pooled_best_mean": float(res["pooled_best"].mean()),
            "null_pooled_best_q95": float(np.quantile(res["pooled_best"], 0.95)),
            "p_pooled_best": float((np.sum(res["pooled_best"] >= pBest) + 1) / (B + 1)),
            "null_strat_R_q025": float(np.quantile(res["strat_R"], 0.025)),
            "null_strat_R_q975": float(np.quantile(res["strat_R"], 0.975)),
            "p_strat_two": float((np.sum(np.abs(res["strat_R"] - 0.5) >= abs(sR - 0.5)) + 1) / (B + 1)),
            "p_strat_lt": float((np.sum(res["strat_R"] <= sR) + 1) / (B + 1)),
            "null_pr_pooled_ge_0729": float(np.mean(res["pooled_best"] >= 0.7286)),
            "null_median_abs_smd": float(np.median(np.abs(res["smd"]))),
        })

    # (b) Fixed canonical 20 up - 10 down (common genes) & (c) Legacy 30 up only (common genes)
    for label, nu, nd, sd_off in [
        ("fixed_20up_10dn_common", 20, 10, 100),
        ("legacy_30up_0dn_common", 30, 0, 200),
    ]:
        res = run_null_draws(
            V_common, len(common_orig), nu, nd,
            y_orig, strata_orig, B=B, seed=20261211 + sd_off,
            cohort0_mask=m78, cohort1_mask=m91,
        )
        for k_arr, arr in res.items():
            orig_arrays[f"{label}_{k_arr}"] = arr
        for st in S:
            pR, pBest, sR = obs_orig[st]
            orig_rows.append({
                "null_type": label,
                "state": st,
                "n_up": nu,
                "n_down": nd,
                "obs_pooled_R": pR,
                "obs_pooled_best": pBest,
                "obs_strat_R": sR,
                "null_pooled_best_mean": float(res["pooled_best"].mean()),
                "null_pooled_best_q95": float(np.quantile(res["pooled_best"], 0.95)),
                "p_pooled_best": float((np.sum(res["pooled_best"] >= pBest) + 1) / (B + 1)),
                "null_strat_R_q025": float(np.quantile(res["strat_R"], 0.025)),
                "null_strat_R_q975": float(np.quantile(res["strat_R"], 0.975)),
                "p_strat_two": float((np.sum(np.abs(res["strat_R"] - 0.5) >= abs(sR - 0.5)) + 1) / (B + 1)),
                "p_strat_lt": float((np.sum(res["strat_R"] <= sR) + 1) / (B + 1)),
                "null_pr_pooled_ge_0729": float(np.mean(res["pooled_best"] >= 0.7286)),
                "null_median_abs_smd": float(np.median(np.abs(res["smd"]))),
            })

    # (d) Legacy 30 up only on union genes (handling NaNs via nanmean, replicating publish_validation.py)
    rng_u = np.random.default_rng(20261511)
    scores_u = np.empty((B, V_union.shape[0]), dtype=float)
    for b in range(B):
        idx = rng_u.choice(V_union.shape[1], size=30, replace=False)
        scores_u[b] = np.nanmean(V_union[:, idx], axis=1)
    u_p_r = auc_vec_exact(scores_u, y_orig)
    u_p_best = np.maximum(u_p_r, 1.0 - u_p_r)
    u_s_r = strat_auc_vec_exact(scores_u, y_orig, strata_orig)
    orig_arrays["legacy_30up_union_pooled_best"] = u_p_best
    orig_arrays["legacy_30up_union_strat_R"] = u_s_r
    for st in ("CIRCUIT_STATE_01", "CIRCUIT_STATE_05"):
        pR, pBest, sR = obs_orig[st]
        orig_rows.append({
            "null_type": "legacy_30up_0dn_union",
            "state": st,
            "n_up": 30,
            "n_down": 0,
            "obs_pooled_R": pR,
            "obs_pooled_best": pBest,
            "obs_strat_R": sR,
            "null_pooled_best_mean": float(u_p_best.mean()),
            "null_pooled_best_q95": float(np.quantile(u_p_best, 0.95)),
            "p_pooled_best": float((np.sum(u_p_best >= pBest) + 1) / (B + 1)),
            "null_strat_R_q025": float(np.quantile(u_s_r, 0.025)),
            "null_strat_R_q975": float(np.quantile(u_s_r, 0.975)),
            "p_strat_two": float((np.sum(np.abs(u_s_r - 0.5) >= abs(sR - 0.5)) + 1) / (B + 1)),
            "p_strat_lt": float((np.sum(u_s_r <= sR) + 1) / (B + 1)),
            "null_pr_pooled_ge_0729": float(np.mean(u_p_best >= 0.7286)),
            "null_median_abs_smd": float("nan"),
        })

    orig_df = pd.DataFrame(orig_rows)
    orig_df.to_csv(RES_DIR / "02_orig_matched_null_summary.csv", index=False)
    np.savez_compressed(RES_DIR / "02_orig_matched_null_arrays.npz", **orig_arrays)
    print("\n=== Original Cohorts (n=76) Random Null Summary ===")
    print(orig_df[orig_df["state"].isin(["CIRCUIT_STATE_01", "CIRCUIT_STATE_05", "CIRCUIT_STATE_03"])].round(4).to_string(index=False))

    # ── 2. Real-Data Random Signature Pooling FPR on Original 2 Cohorts (exact 02_real_random_signatures.py protocol) ──
    rng_fpr = np.random.default_rng(11)
    B_fpr = 2000
    S_fpr = np.empty((B_fpr, len(y_orig)), dtype=float)
    for b in range(B_fpr):
        idx = rng_fpr.choice(len(common_orig), size=30, replace=False)
        S_fpr[b] = V_common[:, idx[:20]].mean(axis=1) - V_common[:, idx[20:]].mean(axis=1)
    g_orig = pd.factorize(co_orig)[0]
    n_orig_pair = [int((g_orig == k).sum()) for k in (0, 1)]
    r_orig_pair = [int(y_orig[g_orig == k].sum()) for k in (0, 1)]
    d_orig = (S_fpr[:, g_orig == 0].mean(1) - S_fpr[:, g_orig == 1].mean(1)) / np.sqrt(
        (S_fpr[:, g_orig == 0].var(1, ddof=1) + S_fpr[:, g_orig == 1].var(1, ddof=1)) / 2.0
    )
    fp, fs, dev, mx = [], [], [], []
    for _ in range(200):
        yp = y_orig.copy()
        for k in (0, 1):
            yp[g_orig == k] = rng_fpr.permutation(yp[g_orig == k])
        a = auc_rows(S_fpr, yp)
        fp.append((p_pooled(S_fpr, yp) < 0.05).mean())
        fs.append((p_strat(S_fpr, yp, g_orig) < 0.05).mean())
        dev.append(np.mean(np.maximum(a, 1.0 - a)))
        mx.append(np.mean(np.maximum(a, 1.0 - a) >= 0.65))
    orig_fpr_row = {
        "cohorts": "GSE78220 + GSE91061",
        "n": str(n_orig_pair),
        "R": str(r_orig_pair),
        "label_baseline": baseline(n_orig_pair, r_orig_pair),
        "median_abs_SMD": float(np.median(np.abs(d_orig))),
        "null_mean_bestdir": float(np.mean(dev)),
        "null_pr_ge_65": float(np.mean(mx)),
        "FPR_pooled": float(np.mean(fp)),
        "FPR_strat": float(np.mean(fs)),
        "real_sig_pooled": float((p_pooled(S_fpr, y_orig) < 0.05).mean()),
        "real_sig_strat": float((p_strat(S_fpr, y_orig, g_orig) < 0.05).mean()),
    }
    ext_fpr = pd.read_csv(CONF_DIR / "results" / "5_real_random_signatures.csv")
    all5_fpr = pd.concat([pd.DataFrame([orig_fpr_row]), ext_fpr], ignore_index=True)
    all5_fpr.to_csv(RES_DIR / "02_real_random_fpr_all5combos.csv", index=False)
    print("\n=== Real-Data Random Signature Pooling FPR (All 5 Combinations) ===")
    print(all5_fpr.round(4).to_string(index=False))

    # ── 3. External 3 Strata (n=191) Structure-Matched Random Null (B=5,000) ──
    NEW = ["Liu2019", "Gide2019_PD1", "Gide2019_combo"]
    ext = scores_all[scores_all["main"] & scores_all["cohort"].isin(NEW)].set_index("sample")
    liu = pd.read_pickle(SUP_DIR / "results" / "expr_liu.pkl")
    gid = pd.read_pickle(SUP_DIR / "results" / "expr_gide.pkl")
    for e in (liu, gid):
        e.columns = [str(c).strip().upper() for c in e.columns]
    liu = liu.T.groupby(level=0).mean().T
    gid = gid.T.groupby(level=0).mean().T
    rl = liu.loc[[s for s in liu.index if s in ext.index]].rank(axis=1, pct=True, method="average")
    rg = gid.loc[[s for s in gid.index if s in ext.index]].rank(axis=1, pct=True, method="average")
    common_ext = sorted((set(rl.columns) & set(rg.columns)) - excluded_bench)
    X_ext = pd.concat([rl[common_ext], rg[common_ext]]).loc[ext.index]
    V_ext = X_ext.to_numpy(dtype=float)
    y_ext = ext["y"].astype(int).to_numpy()
    strata_ext = [np.where(ext["cohort"].to_numpy() == c)[0] for c in NEW]

    ext_rows = []
    ext_arrays: dict[str, np.ndarray] = {}
    ext_common_set = set(common_ext)
    for idx_i, st in enumerate(S):
        up_list = [g.upper() for g in S[st]["up"]]
        dn_list = [g.upper() for g in (S[st]["down"] or [])]
        n_up_e = sum(g in ext_common_set for g in up_list)
        n_dn_e = sum(g in ext_common_set for g in dn_list)
        res_e = run_null_draws(
            V_ext, len(common_ext), n_up_e, n_dn_e,
            y_ext, strata_ext, B=B, seed=20262211 + idx_i,
        )
        ext_arrays[f"{st}_strat_R"] = res_e["strat_R"]
        obs_s = float(strat_auc_vec_exact(ext[f"{st}_score"].to_numpy()[None, :], y_ext, strata_ext)[0])
        ext_rows.append({
            "state": st,
            "n_up": n_up_e,
            "n_down": n_dn_e,
            "obs_strat_R": obs_s,
            "null_median": float(np.median(res_e["strat_R"])),
            "null_q025": float(np.quantile(res_e["strat_R"], 0.025)),
            "null_q975": float(np.quantile(res_e["strat_R"], 0.975)),
            "p_two": float((np.sum(np.abs(res_e["strat_R"] - 0.5) >= abs(obs_s - 0.5)) + 1) / (B + 1)),
            "p_lt": float((np.sum(res_e["strat_R"] <= obs_s) + 1) / (B + 1)),
        })
    ext_df = pd.DataFrame(ext_rows)
    ext_df["p_bonf6"] = np.minimum(ext_df["p_two"] * 6.0, 1.0)
    ext_df.to_csv(RES_DIR / "02_ext_matched_null_summary.csv", index=False)
    np.savez_compressed(RES_DIR / "02_ext_matched_null_arrays.npz", **ext_arrays)
    print("\n=== External 3 Strata (n=191) Matched Null Summary (B=5000) ===")
    print(ext_df.round(4).to_string(index=False))

    # ── 4. Upstream scRNA-seq Dataset Confounding & Original Within/Between Decomposition ──
    act_df = pd.read_csv(RAW_DIR / "melanoma_nmf_activity.tsv", sep="\t")
    meta_df = pd.read_csv(RAW_DIR / "melanoma_pseudobulk_metadata.tsv", sep="\t")[["sample", "dataset"]].drop_duplicates("sample")
    if "dataset" in act_df.columns:
        act_df = act_df.drop(columns="dataset")
    act_df = act_df.merge(meta_df, on="sample")
    act_cols = [c for c in act_df.columns if c.endswith("_activity")]
    dom = act_df[act_cols].idxmax(axis=1).str.replace("CIRCUIT_", "").str.replace("_activity", "")
    ct = pd.crosstab(act_df["dataset"], dom)
    ct.to_csv(RES_DIR / "02_scrna_dataset_crosstab.csv")

    rng_sc = np.random.default_rng(1)
    eta_rows = []
    ds_vals = act_df["dataset"].to_numpy()
    uniq_ds = np.unique(ds_vals)
    for c in act_cols:
        x = act_df[c].to_numpy(dtype=float)
        def calc_eta(d):
            gm = x.mean()
            ssb = sum((d == k).sum() * (x[d == k].mean() - gm) ** 2 for k in uniq_ds)
            return ssb / np.sum((x - gm) ** 2)
        obs_eta = float(calc_eta(ds_vals))
        p_eta = (sum(calc_eta(rng_sc.permutation(ds_vals)) >= obs_eta for _ in range(5000)) + 1) / 5001.0
        eta_rows.append({
            "state": c.replace("CIRCUIT_", "").replace("_activity", ""),
            "eta2": obs_eta,
            "perm_p": p_eta,
            "mean_Jerby": float(act_df.loc[act_df["dataset"] == "Jerby_Arnon_Mel", c].mean()),
            "mean_Pozniak": float(act_df.loc[act_df["dataset"] == "Pozniak_Mel", c].mean()),
            "mean_Tirosh": float(act_df.loc[act_df["dataset"] == "Tirosh_Mel", c].mean()),
        })
    eta_df = pd.DataFrame(eta_rows)
    eta_df.to_csv(RES_DIR / "02_scrna_dataset_eta2.csv", index=False)

    # Original cohorts exact within/between AUROC decomposition across all 13 signatures
    score_cols = [c for c in scores_all.columns if c.endswith("_score")]
    dec_rows = []
    pos_df = orig[orig["y"] == 1]
    neg_df = orig[orig["y"] == 0]
    for col in score_cols:
        W = w = Bt = b = 0.0
        for _, row in pos_df.iterrows():
            v = (row[col] > neg_df[col]).astype(float) + 0.5 * (row[col] == neg_df[col])
            same = (neg_df["cohort"] == row["cohort"]).to_numpy()
            W += float(v[same].sum())
            w += float(same.sum())
            Bt += float(v[~same].sum())
            b += float((~same).sum())
        dec_rows.append({
            "signature": col.replace("CIRCUIT_", "").replace("BENCHMARK_", "").replace("_score", ""),
            "within_R": W / w,
            "between_R": Bt / b,
            "pooled_R": (W + Bt) / (w + b),
            "within_best": max(W / w, 1.0 - W / w),
            "between_best": max(Bt / b, 1.0 - Bt / b),
            "pooled_best": max((W + Bt) / (w + b), 1.0 - (W + Bt) / (w + b)),
            "share_within": w / (w + b),
            "share_between": b / (w + b),
        })
    dec_df = pd.DataFrame(dec_rows)
    dec_df.to_csv(RES_DIR / "02_orig_within_between_decomp.csv", index=False)
    print("\nSaved scRNA confounding tables and original within/between decomposition.")


if __name__ == "__main__":
    main()
