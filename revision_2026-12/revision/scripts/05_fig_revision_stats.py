"""Statistics needed by the v2 (Nature-style) figure revision.

1. External fixed 20-up / 10-down random-signature null (n = 191, three strata), built with the
   same recipe as the original-cohort fixed null in 02_orig_and_ext_matched_null.py, so that
   Fig 3B and Fig 3C show the same reference control on the same axis.
2. Leave-one-stratum-out (reproduces external_validation/results/4_loco.csv exactly) and
   leave-one-study-out, where the two Gide 2019 arms (PD-1 and ipi+PD-1) are held out together.
   The held-out Gide study is scored with the pair-weighted stratified AUROC across its two arms
   (pooling the arms would reintroduce the response-rate confound: 19/41 vs 21/32).

Outputs (results/):
  05_ext_fixed20x10_null.npz, 05_ext_fixed20x10_null_summary.csv
  05_leave_one_stratum_out_check.csv, 05_figv2_leave_one_study_out.csv
"""
from __future__ import annotations

import sys
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
import yaml
from sklearn.linear_model import SGDClassifier
from sklearn.metrics import roc_auc_score as auc
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler

warnings.filterwarnings("ignore")

BASE_DIR = Path(__file__).resolve().parents[1]
PROJECT_ROOT = BASE_DIR.parent
SUP_DIR = PROJECT_ROOT / "external_validation"
RES_DIR = BASE_DIR / "results"

sys.path.insert(0, str(Path(__file__).resolve().parent))
from importlib import import_module  # noqa: E402

null_mod = import_module("02_orig_and_ext_matched_null")
run_null_draws = null_mod.run_null_draws
strat_auc_vec_exact = null_mod.strat_auc_vec_exact

NEW = ["Liu2019", "Gide2019_PD1", "Gide2019_combo"]
OLD = ["GSE78220", "GSE91061"]
ALLC = OLD + NEW
B = 5000


def external_fixed_null(scores_all: pd.DataFrame) -> None:
    K = yaml.safe_load((SUP_DIR / "data_raw" / "repo" / "benchmark_signatures.yml").open("r", encoding="utf-8"))["states"]
    excluded_bench = {str(g).strip().upper() for v in K.values() for part in ("up", "down") for g in (v.get(part) or [])}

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

    res = run_null_draws(V_ext, len(common_ext), 20, 10, y_ext, strata_ext, B=B, seed=20263011)
    null = res["strat_R"]
    np.savez_compressed(RES_DIR / "05_ext_fixed20x10_null.npz", fixed_20up_10dn_common_strat_R=null)

    rows = []
    for st in [f"CIRCUIT_STATE_0{i}" for i in range(1, 7)]:
        obs = float(strat_auc_vec_exact(ext[f"{st}_score"].to_numpy()[None, :], y_ext, strata_ext)[0])
        rows.append({
            "state": st,
            "obs_strat_R": obs,
            "null_q025": float(np.quantile(null, 0.025)),
            "null_q975": float(np.quantile(null, 0.975)),
            "null_median": float(np.median(null)),
            "p_two_vs_fixed": float((np.sum(np.abs(null - 0.5) >= abs(obs - 0.5)) + 1) / (B + 1)),
        })
    df = pd.DataFrame(rows)
    df.insert(1, "n_genes_universe", len(common_ext))
    df.to_csv(RES_DIR / "05_ext_fixed20x10_null_summary.csv", index=False)
    print(f"External fixed 20-up/10-down null (universe = {len(common_ext)} genes, B = {B})")
    print(df.round(4).to_string(index=False))


def mk():
    return make_pipeline(
        StandardScaler(),
        SGDClassifier(loss="log_loss", penalty="elasticnet", l1_ratio=0.5, alpha=1e-3,
                      class_weight="balanced", random_state=7, max_iter=2000),
    )


def strat_auc_from_pred(y: np.ndarray, pred: np.ndarray, strata: np.ndarray) -> float:
    num = den = 0.0
    for s in np.unique(strata):
        m = strata == s
        yk, pk = y[m], pred[m]
        p, q = int(yk.sum()), int(len(yk) - yk.sum())
        num += auc(yk, pk) * p * q
        den += p * q
    return num / den


def leave_out_analyses(scores_all: pd.DataFrame) -> None:
    A = scores_all
    cols = [c for c in A if c.endswith("_score")]
    st = [c for c in cols if c.startswith("CIRCUIT")]
    bm = [c for c in cols if c.startswith("BENCH")]
    M = A[A["main"]].copy()
    M["y"] = M["y"].astype(int)
    Z = M.copy()
    Z[cols] = M.groupby("cohort")[cols].transform(lambda v: (v - v.mean()) / v.std())

    # (a) leave-one-stratum-out: exact reproduction of 4_loco.csv
    L = []
    for nm, F in [("6 states", st), ("7 benchmarks", bm)]:
        for tag, D in [("raw", M), ("within-cohort z", Z)]:
            for k in ALLC:
                tr, te = D[D.cohort != k], D[D.cohort == k]
                pr = mk().fit(tr[F].values, tr.y).predict_proba(te[F].values)[:, 1]
                L.append(dict(model=nm, scale=tag, heldout=k, auroc=auc(te.y, pr)))
    L = pd.DataFrame(L)
    ref = pd.read_csv(SUP_DIR / "results" / "4_loco.csv")
    chk = L.merge(ref, on=["model", "scale", "heldout"], suffixes=("", "_ref"))
    max_diff = float(np.max(np.abs(chk["auroc"] - chk["auroc_ref"])))
    print(f"\nLeave-one-stratum-out reproduction vs 4_loco.csv: max |diff| = {max_diff:.2e}")
    assert max_diff < 1e-12, "stratum-level reproduction failed; study-level results would not be comparable"
    L.to_csv(RES_DIR / "05_leave_one_stratum_out_check.csv", index=False)

    # (b) leave-one-study-out: Gide PD-1 and Gide ipi+PD-1 held out together
    study_of = {"GSE78220": "GSE78220", "GSE91061": "GSE91061", "Liu2019": "Liu2019",
                "Gide2019_PD1": "Gide2019", "Gide2019_combo": "Gide2019"}
    S = []
    for nm, F in [("6 states", st), ("7 benchmarks", bm)]:
        for tag, D in [("raw", M), ("within-cohort z", Z)]:
            study = D["cohort"].map(study_of)
            for k in ["GSE78220", "GSE91061", "Liu2019", "Gide2019"]:
                tr, te = D[study != k], D[study == k]
                pr = mk().fit(tr[F].values, tr.y).predict_proba(te[F].values)[:, 1]
                yv = te.y.to_numpy()
                row = dict(model=nm, scale=tag, heldout_study=k, n_test=len(te),
                           auroc_study=strat_auc_from_pred(yv, pr, te.cohort.to_numpy()))
                if k == "Gide2019":
                    for arm in ["Gide2019_PD1", "Gide2019_combo"]:
                        m = te.cohort.to_numpy() == arm
                        row[f"auroc_{arm}"] = auc(yv[m], pr[m])
                S.append(row)
    S = pd.DataFrame(S)
    S.to_csv(RES_DIR / "05_figv2_leave_one_study_out.csv", index=False)

    pv_stratum = L.pivot_table(index=["model", "scale"], columns="heldout", values="auroc")[ALLC]
    pv_stratum["mean_5_strata"] = pv_stratum.mean(axis=1)
    pv_study = S.pivot_table(index=["model", "scale"], columns="heldout_study", values="auroc_study")[
        ["GSE78220", "GSE91061", "Liu2019", "Gide2019"]]
    pv_study["mean_4_studies"] = pv_study.mean(axis=1)
    print("\nLeave-one-stratum-out (5 strata)\n", pv_stratum.round(3).to_string())
    print("\nLeave-one-study-out (4 studies; Gide arms held out together, stratified AUROC)\n",
          pv_study.round(3).to_string())
    print("\nGide arms when held out together\n",
          S[S.heldout_study == "Gide2019"][["model", "scale", "auroc_Gide2019_PD1", "auroc_Gide2019_combo",
                                            "auroc_study"]].round(3).to_string(index=False))


def main() -> None:
    scores_all = pd.read_csv(SUP_DIR / "results" / "scores_all_cohorts.csv")
    external_fixed_null(scores_all)
    leave_out_analyses(scores_all)


if __name__ == "__main__":
    main()
