"""Compute 4-study leave-one-study-out generalization (holding both Gide2019 arms out simultaneously)."""
from __future__ import annotations

import warnings
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import rankdata
from sklearn.linear_model import SGDClassifier
from sklearn.metrics import roc_auc_score
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler

warnings.filterwarnings("ignore")

BASE_DIR = Path(__file__).resolve().parents[1]
SUP_DIR = BASE_DIR.parent / "external_validation"
RES_DIR = BASE_DIR / "results"


def make_model():
    return make_pipeline(
        StandardScaler(),
        SGDClassifier(
            loss="log_loss",
            penalty="elasticnet",
            l1_ratio=0.5,
            alpha=1e-3,
            class_weight="balanced",
            random_state=7,
            max_iter=2000,
        ),
    )


def stratified_auroc(df_sub: pd.DataFrame, probs: np.ndarray) -> float:
    num = den = 0.0
    for _, grp in df_sub.groupby("cohort"):
        idx = df_sub.index.get_indexer(grp.index)
        y = grp["y"].to_numpy(dtype=int)
        p = probs[idx]
        rk = rankdata(p)
        n1 = int(y.sum())
        n0 = len(y) - n1
        num += float(rk[y == 1].sum()) - n1 * (n1 + 1) / 2.0
        den += n1 * n0
    return float(num / den)


def main() -> None:
    df = pd.read_csv(SUP_DIR / "results" / "scores_all_cohorts.csv")
    main_df = df[df["main"]].copy()
    main_df["y"] = main_df["y"].astype(int)

    score_cols = [c for c in main_df.columns if c.endswith("_score")]
    state_cols = [c for c in score_cols if c.startswith("CIRCUIT")]
    bench_cols = [c for c in score_cols if c.startswith("BENCH")]

    z_df = main_df.copy()
    z_df[score_cols] = main_df.groupby("cohort")[score_cols].transform(lambda s: (s - s.mean()) / s.std())

    for d in (main_df, z_df):
        d["study"] = d["cohort"].replace({"Gide2019_PD1": "Gide2019", "Gide2019_combo": "Gide2019"})

    studies = ["GSE78220", "GSE91061", "Liu2019", "Gide2019"]
    rows = []
    for model_name, feats in [("6 states", state_cols), ("7 benchmarks", bench_cols)]:
        for scale_name, data in [("raw", main_df), ("within-cohort z", z_df)]:
            study_vals = {}
            for st in studies:
                tr = data[data["study"] != st]
                te = data[data["study"] == st]
                probs = make_model().fit(tr[feats].values, tr["y"].values).predict_proba(te[feats].values)[:, 1]
                if st == "Gide2019":
                    val_strat = stratified_auroc(te, probs)
                    val_pool = float(roc_auc_score(te["y"].values, probs))
                    m_pd1 = (te["cohort"] == "Gide2019_PD1").values
                    m_cmb = (te["cohort"] == "Gide2019_combo").values
                    v_pd1 = float(roc_auc_score(te["y"].values[m_pd1], probs[m_pd1]))
                    v_cmb = float(roc_auc_score(te["y"].values[m_cmb], probs[m_cmb]))
                    study_vals[st] = val_strat
                    rows.append({"model": model_name, "scale": scale_name, "heldout_study": "Gide2019_strat", "n_test": len(te), "auroc": val_strat})
                    rows.append({"model": model_name, "scale": scale_name, "heldout_study": "Gide2019_pooled", "n_test": len(te), "auroc": val_pool})
                    rows.append({"model": model_name, "scale": scale_name, "heldout_study": "Gide2019_PD1_arm", "n_test": int(m_pd1.sum()), "auroc": v_pd1})
                    rows.append({"model": model_name, "scale": scale_name, "heldout_study": "Gide2019_combo_arm", "n_test": int(m_cmb.sum()), "auroc": v_cmb})
                else:
                    v = float(roc_auc_score(te["y"].values, probs))
                    study_vals[st] = v
                    rows.append({"model": model_name, "scale": scale_name, "heldout_study": st, "n_test": len(te), "auroc": v})
            mean4 = float(np.mean([study_vals[s] for s in studies]))
            rows.append({"model": model_name, "scale": scale_name, "heldout_study": "4_study_mean", "n_test": int(len(data)), "auroc": mean4})

    out_df = pd.DataFrame(rows)
    out_path = RES_DIR / "05_leave_one_study_out.csv"
    out_df.to_csv(out_path, index=False)
    print(out_df.round(4).to_string(index=False))
    print(f"\nSaved {out_path}")


if __name__ == "__main__":
    main()
