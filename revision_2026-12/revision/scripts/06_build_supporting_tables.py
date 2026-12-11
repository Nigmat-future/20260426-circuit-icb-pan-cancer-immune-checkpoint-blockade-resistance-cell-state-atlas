"""Build Supporting Information Excel workbook (S1_to_S4_Tables.xlsx) for PLOS ONE submission."""
from __future__ import annotations

from pathlib import Path

import openpyxl
from openpyxl.styles import Alignment, Font, PatternFill
import pandas as pd
import yaml

BASE_DIR = Path(__file__).resolve().parents[1]
PROJECT_ROOT = BASE_DIR.parent
SUP_DIR = PROJECT_ROOT / "external_validation"
CONF_DIR = PROJECT_ROOT / "pooling_diagnostics"
RES_DIR = BASE_DIR / "results"
MAN_DIR = BASE_DIR / "manuscript"
MAN_DIR.mkdir(parents=True, exist_ok=True)


THEMES = {
    "CIRCUIT_STATE_01": "Oxidative stress / Wnt",
    "CIRCUIT_STATE_02": "Interferon / ECM",
    "CIRCUIT_STATE_03": "Melanocyte dedifferentiation",
    "CIRCUIT_STATE_04": "Protein folding / proliferation",
    "CIRCUIT_STATE_05": "Ribosome biogenesis / mitochondrial metabolism",
    "CIRCUIT_STATE_06": "Signaling / secretory",
}


def build_s1() -> pd.DataFrame:
    s_yml = yaml.safe_load((SUP_DIR / "data_raw/repo/state_signatures.yml").open("r", encoding="utf-8"))["states"]
    b_yml = yaml.safe_load((SUP_DIR / "data_raw/repo/benchmark_signatures.yml").open("r", encoding="utf-8"))["states"]
    rows = []
    for name, spec in s_yml.items():
        up = [str(g).strip() for g in (spec.get("up") or [])]
        dn = [str(g).strip() for g in (spec.get("down") or [])]
        rows.append({
            "Signature_ID": name,
            "Class": "CIRCUIT NMF state",
            "Biological_Theme": THEMES.get(name, spec.get("description", "")),
            "N_Up": len(up),
            "N_Down": len(dn),
            "Up_Genes": ", ".join(up),
            "Down_Genes": ", ".join(dn),
        })
    for name, spec in b_yml.items():
        up = [str(g).strip() for g in (spec.get("up") or [])]
        dn = [str(g).strip() for g in (spec.get("down") or [])]
        rows.append({
            "Signature_ID": name,
            "Class": "Benchmark signature",
            "Biological_Theme": spec.get("description", ""),
            "N_Up": len(up),
            "N_Down": len(dn),
            "Up_Genes": ", ".join(up),
            "Down_Genes": ", ".join(dn) if dn else "(none)",
        })
    return pd.DataFrame(rows)


def build_s2() -> pd.DataFrame:
    dl = pd.read_csv(SUP_DIR / "results/2_per_cohort_delong.csv")
    all_s = pd.read_csv(SUP_DIR / "results/2_all_signatures.csv").set_index("sig")
    cohorts = ["GSE78220", "GSE91061", "Liu2019", "Gide2019_PD1", "Gide2019_combo"]
    dl_idx = dl.set_index(["sig", "cohort"])
    rows = []
    for sig in all_s.index:
        row = {"Signature": sig}
        for c in cohorts:
            r = dl_idx.loc[(sig, c)]
            row[f"{c}_AUROC_95CI"] = f"{r['auroc_R']:.3f} ({r['lo']:.3f}-{r['hi']:.3f})"
        s = all_s.loc[sig]
        row["Strat_Orig_n76"] = round(float(s["strat_old"]), 4)
        row["P_Orig_TwoSided"] = round(float(s["pold_two"]), 4)
        row["Strat_Ext_n191"] = round(float(s["strat_new"]), 4)
        row["P_Ext_TwoSided"] = round(float(s["pnew_two"]), 4)
        row["BH_q_Ext"] = round(float(s["q_new"]), 4)
        row["Strat_All5_n267"] = round(float(s["strat_5"]), 4)
        row["P_All5_TwoSided"] = round(float(s["p5_two"]), 4)
        row["BH_q_All5"] = round(float(s["q5"]), 4)
        row["RE_Meta_AUROC_95CI"] = f"{s['meta']:.3f} ({s['meta_lo']:.3f}-{s['meta_hi']:.3f})"
        row["Meta_I2"] = round(float(s["I2"]), 3)
        rows.append(row)
    return pd.DataFrame(rows)


def build_s3() -> pd.DataFrame:
    sens = pd.read_csv(SUP_DIR / "results/6_sensitivity.csv")
    pur = pd.read_csv(SUP_DIR / "results/6_liu_purity.csv")
    sens["Analysis_Block"] = "Sensitivity stratified AUROC"
    sens = sens.rename(columns={"setting": "Setting_or_Cohort", "sig": "Signature", "strat": "AUROC_or_Rho", "p_two": "TwoSided_P"})
    pur_rows = pd.DataFrame({
        "Analysis_Block": "Liu2019 Spearman purity correlation (AUROC purity alone = 0.392)",
        "Setting_or_Cohort": "Liu2019 (n=118)",
        "n": 118,
        "R": 47,
        "Signature": pur["sig"],
        "AUROC_or_Rho": pur["rho"],
        "TwoSided_P": None,
    })
    return pd.concat([sens[["Analysis_Block", "Setting_or_Cohort", "n", "R", "Signature", "AUROC_or_Rho", "TwoSided_P"]], pur_rows], ignore_index=True)


def build_s4() -> pd.DataFrame:
    g = pd.read_csv(CONF_DIR / "results/2_null_grid.csv")
    g.insert(0, "Section", "Null_Simulation_Grid")
    eff = pd.read_csv(CONF_DIR / "results/3_effect_bias_power.csv")
    eff.insert(0, "Section", "True_Effect_Bias_Power_Grid")
    cvn = pd.read_csv(CONF_DIR / "results/4_cv_null.csv")
    cvn.insert(0, "Section", "Multivariable_Null_CV_LOSO")
    fpr = pd.read_csv(RES_DIR / "02_real_random_fpr_all5combos.csv")
    fpr.insert(0, "Section", "Real_Data_Random_Signature_FPR")
    base = pd.read_csv(CONF_DIR / "results/8_label_baseline_combinations.csv")
    base.insert(0, "Section", "Cohort_Label_Baselines")
    # Write each to separate nicely spaced blocks on one sheet or stack with empty spacer rows
    return pd.concat([fpr, g, eff, cvn, base], ignore_index=True, sort=False)


def style_sheet(ws, df: pd.DataFrame) -> None:
    header_fill = PatternFill(start_color="E8EEF5", end_color="E8EEF5", fill_type="solid")
    header_font = Font(name="Arial", size=10, bold=True, color="111111")
    body_font = Font(name="Arial", size=10, color="111111")
    ws.freeze_panes = "A2"
    for c_idx in range(1, len(df.columns) + 1):
        cell = ws.cell(row=1, column=c_idx)
        cell.fill = header_fill
        cell.font = header_font
        cell.alignment = Alignment(horizontal="left", vertical="center", wrap_text=True)
    for r_idx in range(2, len(df) + 2):
        for c_idx in range(1, len(df.columns) + 1):
            cell = ws.cell(row=r_idx, column=c_idx)
            cell.font = body_font
            cell.alignment = Alignment(horizontal="left", vertical="top", wrap_text=True)
    for c_idx, col_name in enumerate(df.columns, start=1):
        col_letter = openpyxl.utils.get_column_letter(c_idx)
        max_len = max([len(str(col_name))] + [len(str(v)) for v in df[col_name].dropna().tolist()[:50]])
        ws.column_dimensions[col_letter].width = min(max(max_len + 3, 12), 52)


def main() -> None:
    s1, s2, s3 = build_s1(), build_s2(), build_s3()
    fpr = pd.read_csv(RES_DIR / "02_real_random_fpr_all5combos.csv")
    g = pd.read_csv(CONF_DIR / "results/2_null_grid.csv")
    eff = pd.read_csv(CONF_DIR / "results/3_effect_bias_power.csv")
    cvn = pd.read_csv(CONF_DIR / "results/4_cv_null.csv")
    base = pd.read_csv(CONF_DIR / "results/8_label_baseline_combinations.csv")

    out_xlsx = MAN_DIR / "S1_to_S4_Tables.xlsx"
    with pd.ExcelWriter(out_xlsx, engine="openpyxl") as writer:
        s1.to_excel(writer, sheet_name="S1_Table_Signatures", index=False)
        s2.to_excel(writer, sheet_name="S2_Table_All13_PerStratum", index=False)
        s3.to_excel(writer, sheet_name="S3_Table_Sensitivity_Purity", index=False)
        fpr.to_excel(writer, sheet_name="S4a_Real_Random_FPR", index=False)
        g.to_excel(writer, sheet_name="S4b_Null_Sim_Grid", index=False)
        eff.to_excel(writer, sheet_name="S4c_Effect_Power_Sim", index=False)
        cvn.to_excel(writer, sheet_name="S4d_Multivar_Null_Sim", index=False)
        base.to_excel(writer, sheet_name="S4e_Label_Baselines", index=False)

    wb = openpyxl.load_workbook(out_xlsx)
    dfs = {
        "S1_Table_Signatures": s1,
        "S2_Table_All13_PerStratum": s2,
        "S3_Table_Sensitivity_Purity": s3,
        "S4a_Real_Random_FPR": fpr,
        "S4b_Null_Sim_Grid": g,
        "S4c_Effect_Power_Sim": eff,
        "S4d_Multivar_Null_Sim": cvn,
        "S4e_Label_Baselines": base,
    }
    for name, df in dfs.items():
        style_sheet(wb[name], df)
    wb.save(out_xlsx)
    print(f"Saved {out_xlsx} with sheets: {wb.sheetnames}")


if __name__ == "__main__":
    main()
