"""Download raw GEO expression matrices and repo reference tables, then verify exact score reproduction."""
from __future__ import annotations

import importlib.util
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import requests

BASE_DIR = Path(__file__).resolve().parents[1]
PROJECT_ROOT = BASE_DIR.parent
SUP_DIR = PROJECT_ROOT / "external_validation"
RAW_DIR = BASE_DIR / "data_raw"
RES_DIR = BASE_DIR / "results"
RAW_DIR.mkdir(parents=True, exist_ok=True)
RES_DIR.mkdir(parents=True, exist_ok=True)

GITHUB_BASE = (
    "https://raw.githubusercontent.com/Nigmat-future/"
    "20260426-circuit-icb-pan-cancer-immune-checkpoint-blockade-resistance-cell-state-atlas/"
    "d59b20d2312e3c39b39104c191257469fd127117/results/tables/melanoma_only/"
)

DOWNLOADS: dict[str, str] = {
    "GSE78220_PatientFPKM.xlsx": (
        "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE78nnn/GSE78220/suppl/GSE78220_PatientFPKM.xlsx"
    ),
    "GSE91061_BMS038109Sample.hg19KnownGene.fpkm.csv.gz": (
        "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE91nnn/GSE91061/suppl/"
        "GSE91061_BMS038109Sample.hg19KnownGene.fpkm.csv.gz"
    ),
    "Homo_sapiens.gene_info.gz": (
        "https://ftp.ncbi.nlm.nih.gov/gene/DATA/GENE_INFO/Mammalia/Homo_sapiens.gene_info.gz"
    ),
    "melanoma_k_scan.tsv": GITHUB_BASE + "melanoma_k_scan.tsv",
    "melanoma_top15_markers.tsv": GITHUB_BASE + "melanoma_top15_markers.tsv",
    "melanoma_nmf_activity.tsv": GITHUB_BASE + "melanoma_nmf_activity.tsv",
    "melanoma_pseudobulk_metadata.tsv": GITHUB_BASE + "melanoma_pseudobulk_metadata.tsv",
    "melanoma_random_signature_null.tsv": GITHUB_BASE + "validation/melanoma_random_signature_null.tsv",
    "melanoma_random_signature_pvalues.tsv": GITHUB_BASE + "validation/melanoma_random_signature_pvalues.tsv",
}


def download_file(url: str, dest: Path) -> None:
    if dest.exists() and dest.stat().st_size > 0:
        print(f"Skipping existing {dest.name} ({dest.stat().st_size:,} bytes)")
        return
    print(f"Downloading {dest.name} from {url} ...")
    with requests.get(url, stream=True, timeout=120, headers={"User-Agent": "Mozilla/5.0"}) as r:
        r.raise_for_status()
        tmp = dest.with_suffix(dest.suffix + ".part")
        with tmp.open("wb") as f:
            for chunk in r.iter_content(chunk_size=1024 * 256):
                if chunk:
                    f.write(chunk)
        tmp.replace(dest)
    print(f"  Saved {dest.name} ({dest.stat().st_size:,} bytes)")


def read_ncbi_gene_info(path: Path) -> pd.DataFrame:
    columns = [
        "tax_id",
        "GeneID",
        "Symbol",
        "LocusTag",
        "Synonyms",
        "dbXrefs",
        "chromosome",
        "map_location",
        "description",
        "type_of_gene",
        "Symbol_from_nomenclature_authority",
        "Full_name_from_nomenclature_authority",
        "Nomenclature_status",
        "Other_designations",
        "Modification_date",
        "Feature_type",
    ]
    df = pd.read_csv(path, sep="\t", comment="#", names=columns, compression="infer", dtype={"GeneID": str})
    return df[["GeneID", "Symbol"]].drop_duplicates()


def collapse_duplicate_genes(df: pd.DataFrame, gene_col: str) -> pd.DataFrame:
    values = df.dropna(subset=[gene_col]).copy()
    numeric_cols = [col for col in values.columns if col != gene_col]
    values[numeric_cols] = values[numeric_cols].apply(pd.to_numeric, errors="coerce")
    return values.groupby(gene_col, as_index=False)[numeric_cols].mean()


def load_gse78220_expr(xlsx_path: Path) -> pd.DataFrame:
    expr = pd.read_excel(xlsx_path, sheet_name="FPKM")
    expr = expr.rename(columns={"Gene": "gene"})
    expr = collapse_duplicate_genes(expr, "gene")
    out = expr.set_index("gene").T.reset_index().rename(columns={"index": "sample"})
    out["sample"] = "GSE78220::" + out["sample"].astype(str)
    return out


def load_gse91061_expr(csv_gz_path: Path, gene_info_path: Path) -> pd.DataFrame:
    expr = pd.read_csv(csv_gz_path, compression="infer", dtype={0: str})
    first = expr.columns[0]
    expr = expr.rename(columns={first: "GeneID"})
    expr["GeneID"] = expr["GeneID"].astype(str).str.replace(r"\.0$", "", regex=True).str.strip()
    gene_info = read_ncbi_gene_info(gene_info_path)
    expr = expr.merge(gene_info, on="GeneID", how="left")
    expr = expr.drop(columns=["GeneID"])
    expr = expr.rename(columns={"Symbol": "gene"})
    expr = collapse_duplicate_genes(expr, "gene")
    out = expr.set_index("gene").T.reset_index().rename(columns={"index": "sample"})
    out["sample"] = "GSE91061::" + out["sample"].astype(str)
    return out


def main() -> None:
    for fname, url in DOWNLOADS.items():
        download_file(url, RAW_DIR / fname)

    # Load repo scoring function & frozen signatures
    sig_spec = importlib.util.spec_from_file_location("sig", SUP_DIR / "data_raw" / "repo" / "signature.py")
    sig = importlib.util.module_from_spec(sig_spec)
    sys.modules["sig"] = sig
    assert sig_spec.loader is not None
    sig_spec.loader.exec_module(sig)

    S = sig.load_signatures(SUP_DIR / "data_raw" / "repo" / "state_signatures.yml")
    K = sig.load_signatures(SUP_DIR / "data_raw" / "repo" / "benchmark_signatures.yml")
    ALL = {**S, **K}

    scores_all = pd.read_csv(SUP_DIR / "results" / "scores_all_cohorts.csv")
    orig_main = scores_all[scores_all["main"] & scores_all["cohort"].isin(["GSE78220", "GSE91061"])].copy()
    repo_full = pd.read_csv(SUP_DIR / "data_raw" / "repo" / "melanoma_all_scores.tsv", sep="\t")
    repo_full = repo_full[repo_full["validation_split"] == "melanoma"].copy()

    # Load and align GEO matrices
    e78_full = load_gse78220_expr(RAW_DIR / "GSE78220_PatientFPKM.xlsx")
    e91_full = load_gse91061_expr(
        RAW_DIR / "GSE91061_BMS038109Sample.hg19KnownGene.fpkm.csv.gz",
        RAW_DIR / "Homo_sapiens.gene_info.gz",
    )

    s78 = orig_main.loc[orig_main["cohort"] == "GSE78220", "sample"].tolist()
    s91 = orig_main.loc[orig_main["cohort"] == "GSE91061", "sample"].tolist()
    assert len(s78) == 27 and len(s91) == 49, f"Unexpected counts: {len(s78)}, {len(s91)}"

    e78 = e78_full.set_index("sample").loc[s78].reset_index()
    e91 = e91_full.set_index("sample").loc[s91].reset_index()
    assert len(e78) == 27 and len(e91) == 49
    print(f"GSE78220 matched matrix: {e78.shape}, GSE91061 matched matrix: {e91.shape}")

    # Score and verify exact reproduction
    sc78 = sig.rank_state_scores(e78, ALL, min_genes_present=3)
    sc91 = sig.rank_state_scores(e91, ALL, min_genes_present=3)

    rows = []
    for cohort, sc_df in [("GSE78220", sc78), ("GSE91061", sc91)]:
        ref_scores = orig_main[orig_main["cohort"] == cohort].set_index("sample").loc[sc_df["sample"]]
        ref_repo = repo_full[repo_full["cohort_id"] == cohort].set_index("sample").loc[sc_df["sample"]]
        sc_idx = sc_df.set_index("sample")
        for sig_name in ALL:
            col = f"{sig_name}_score"
            ncol = f"{sig_name}_n_genes_present"
            diff = np.abs(sc_idx[col].values - ref_scores[col].values)
            n_recomp = int(sc_idx[ncol].iloc[0])
            n_repo = int(ref_repo[ncol].iloc[0]) if ncol in ref_repo.columns else -1
            rows.append(
                {
                    "cohort": cohort,
                    "signature": sig_name,
                    "max_abs_diff": float(np.max(diff)),
                    "mean_abs_diff": float(np.mean(diff)),
                    "n_genes_present_recomputed": n_recomp,
                    "n_genes_present_repo": n_repo,
                    "n_genes_match": n_recomp == n_repo,
                }
            )

    chk = pd.DataFrame(rows)
    chk.to_csv(RES_DIR / "01_score_reproduction_check.csv", index=False)
    print("\n=== Score Reproduction Verification ===")
    print(chk.to_string(index=False))

    max78 = chk.loc[chk["cohort"] == "GSE78220", "max_abs_diff"].max()
    max91 = chk.loc[chk["cohort"] == "GSE91061", "max_abs_diff"].max()
    print(f"\nMax abs diff: GSE78220 = {max78:.3e}, GSE91061 = {max91:.3e}")
    assert max78 < 1e-12, f"GSE78220 reproduction exceeded tolerance: {max78}"
    assert max91 < 1e-3, f"GSE91061 reproduction exceeded tolerance: {max91}"

    # Save expression pickles (sample index, uppercase gene columns)
    e78_save = sig.prepare_expression(e78)
    e91_save = sig.prepare_expression(e91)
    e78_save.to_pickle(RES_DIR / "expr_gse78220.pkl")
    e91_save.to_pickle(RES_DIR / "expr_gse91061.pkl")
    print(f"Saved expr_gse78220.pkl {e78_save.shape} and expr_gse91061.pkl {e91_save.shape}")


if __name__ == "__main__":
    main()
