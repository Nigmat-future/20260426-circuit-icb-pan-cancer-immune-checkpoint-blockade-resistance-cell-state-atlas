"""v2 figures: Nature-style visual language under PLOS ONE technical constraints.

Design language taken from Nature figures: one semantic palette shared by all six figures,
thin strokes, regular-weight text, direct labels instead of legends where possible, lollipop /
dot plots instead of truncated bars. Technical constraints kept from PLOS ONE: Arial, all text
>= 8 pt, width <= 7.5 in, height <= 8.75 in, 300 dpi RGB LZW TIFF, uppercase panel letters.

Statistical-calibre fixes (v2):
  * Fig 3B/3C: both histograms are the same control (fixed 20-up/10-down random signatures);
    only observed AUROCs are drawn on them. Each state's own size-matched test is listed in 3D.
    3A reports the Holm-adjusted one-sided P (primary) and BH q (benchmarks), labelled.
  * Fig 4C is labelled leave-one-stratum-out; 4D adds leave-one-study-out (Gide arms together).
  * Fig 6C reports the 93% figure as in-sample overlap; 6B uses horizontal rows (no label clash).

Writes figures_nature/FigN_*.pdf plus the combined CIRCUIT-ICB_Figures_1-6.pdf
(add --tiff for submission TIFFs); the Phase-1 figures/ folder is left untouched.
"""
from __future__ import annotations

import io
import sys
from pathlib import Path

import matplotlib as mpl

mpl.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from matplotlib.colors import LinearSegmentedColormap  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.patches import Patch, Rectangle  # noqa: E402
from matplotlib.transforms import ScaledTranslation  # noqa: E402
from PIL import Image  # noqa: E402
from scipy.stats import rankdata  # noqa: E402

BASE_DIR = Path(__file__).resolve().parents[1]
PROJECT_ROOT = BASE_DIR.parent
SUP_DIR = PROJECT_ROOT / "external_validation"
CONF_DIR = PROJECT_ROOT / "pooling_diagnostics"
RAW_DIR = BASE_DIR / "data_raw"
RES_DIR = BASE_DIR / "results"
FIG_DIR = BASE_DIR / "figures_nature"
FIG_DIR.mkdir(parents=True, exist_ok=True)

# ---------------------------------------------------------------------------
# Shared palette (same meaning in every figure)
#   blue  = original discovery cohorts (GSE78220 + GSE91061) / stratified test
#   teal  = external validation strata (Liu 2019, Gide PD-1, Gide ipi+PD-1)
#   red   = unstratified pooled analysis (cohort-confounded)
#   ochre = exploratory STATE_03 signal
#   greys = nulls, references, benchmark signatures
# ---------------------------------------------------------------------------
C = {
    "orig": "#2B5A8C",
    "orig_mid": "#5A85B3",
    "orig_light": "#9CBADB",
    "orig_pale": "#E3ECF5",
    "ext": "#1D7568",
    "ext_light": "#8CC4B9",
    "pooled": "#C0452F",
    "explor": "#B97A12",
    "bench": "#595959",
    "null": "#C8C8C8",
    "band": "#EBEBEB",
    "ref": "#8A8A8A",
    "ink": "#1A1A1A",
    "muted": "#555555",
    "rule": "#D6D6D6",
    "zebra": "#F3F3F3",
}

mpl.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial"],
    "mathtext.fontset": "custom",
    "mathtext.rm": "Arial",
    "mathtext.it": "Arial:italic",
    "mathtext.bf": "Arial:bold",
    "font.size": 8.0,
    "axes.titlesize": 8.5,
    "axes.titleweight": "bold",
    "axes.titlelocation": "left",
    "axes.titlepad": 5.0,
    "axes.labelsize": 8.0,
    "axes.labelpad": 3.0,
    "xtick.labelsize": 8.0,
    "ytick.labelsize": 8.0,
    "legend.fontsize": 8.0,
    "axes.linewidth": 0.6,
    "axes.edgecolor": C["ink"],
    "axes.labelcolor": C["ink"],
    "text.color": C["ink"],
    "axes.spines.top": False,
    "axes.spines.right": False,
    "xtick.color": C["ink"],
    "ytick.color": C["ink"],
    "xtick.major.width": 0.6,
    "ytick.major.width": 0.6,
    "xtick.major.size": 2.5,
    "ytick.major.size": 2.5,
    "xtick.major.pad": 2.0,
    "ytick.major.pad": 2.0,
    "legend.frameon": False,
    "legend.handletextpad": 0.4,
    "legend.borderaxespad": 0.2,
    "legend.columnspacing": 1.1,
    "legend.handlelength": 1.4,
    "lines.linewidth": 1.0,
    "pdf.fonttype": 42,
    "svg.fonttype": "none",
    "savefig.dpi": 300,
    "figure.dpi": 150,
})

LETTER_SIZE = 12.0


# PDF only by default. Pass --tiff to also write the 300-dpi RGB LZW TIFF that
# PLOS ONE requires at submission (rendered straight to TIFF, no PNG/SVG left behind).
WRITE_TIFF = "--tiff" in sys.argv[1:]
FIG_STEMS = [
    "Fig1_nmf_k_scan",
    "Fig2_marker_specificity",
    "Fig3_external_validation_and_null",
    "Fig4_multivariable_cv_loco",
    "Fig5_all_signatures_and_confounding",
    "Fig6_mechanistic_diagnostics",
]
COMBINED_PDF = "CIRCUIT-ICB_Figures_1-6.pdf"


def save(fig: plt.Figure, stem: str) -> None:
    pdf_path = FIG_DIR / f"{stem}.pdf"
    fig.savefig(pdf_path, facecolor="white")
    w_in, h_in = fig.get_size_inches()
    if WRITE_TIFF:
        buf = io.BytesIO()
        fig.savefig(buf, format="png", dpi=300, facecolor="white")
        buf.seek(0)
        with Image.open(buf) as im:
            im.convert("RGB").save(FIG_DIR / f"{stem}.tif", format="TIFF",
                                   compression="tiff_lzw", dpi=(300, 300))
    plt.close(fig)
    print(f"Saved {stem}.pdf ({w_in:.2f} x {h_in:.2f} in){' + .tif' if WRITE_TIFF else ''}")


def combine_pdfs() -> Path:
    """Merge the six single-figure PDFs, in order, into one vector PDF with bookmarks."""
    from pypdf import PdfReader, PdfWriter

    writer = PdfWriter()
    for i, stem in enumerate(FIG_STEMS, 1):
        reader = PdfReader(FIG_DIR / f"{stem}.pdf")
        writer.add_page(reader.pages[0])
        writer.add_outline_item(f"Fig {i}", len(writer.pages) - 1)
    writer.add_metadata({"/Title": "CIRCUIT-ICB PLOS ONE revision: Figures 1-6"})
    out = FIG_DIR / COMBINED_PDF
    with open(out, "wb") as fh:
        writer.write(fh)
    return out


def add_letters(fig: plt.Figure, specs: list[tuple]) -> None:
    """Place uppercase panel letters after layout.

    specs: (ax, letter, mode[, extra_artist]); mode 'left' = flush with the figure's left margin,
    'tight' = at the left edge of the axes' decorations. Letters sit at the top of the panel.
    """
    fig.draw_without_rendering()
    renderer = fig.canvas.get_renderer()
    inv = fig.transFigure.inverted()
    for spec in specs:
        ax, letter, mode = spec[:3]
        extra = spec[3] if len(spec) > 3 else None
        bb = ax.get_tightbbox(renderer)
        x0, y1 = inv.transform((bb.x0, bb.y1))
        if extra is not None:
            eb = extra.get_window_extent(renderer)
            y1 = max(y1, inv.transform((0, eb.y1))[1])
        x = 0.004 if mode == "left" else x0 - 0.004
        fig.text(x, y1, letter, fontsize=LETTER_SIZE, fontweight="bold", ha="left", va="top")


def fmt_p(p: float) -> str:
    if p < 0.001:
        return "$P$ < 0.001"
    return f"$P$ = {p:.3f}"


# ---------------------------------------------------------------------------
# Figure 1. NMF rank selection
# ---------------------------------------------------------------------------
def draw_fig1() -> None:
    df = pd.read_csv(RAW_DIR / "melanoma_k_scan.tsv", sep="\t")
    k = df["n_components"].to_numpy()
    stab = df["stability"].to_numpy()
    err = df["reconstruction_error"].to_numpy()
    err_sd = df["reconstruction_error_std"].to_numpy()
    sel = int(df.loc[df["stability"] >= 0.95, "n_components"].max())
    i_sel = int(np.where(k == sel)[0][0])

    fig, (ax_a, ax_b) = plt.subplots(2, 1, figsize=(4.6, 3.55), sharex=True, layout="constrained")
    for ax in (ax_a, ax_b):
        ax.axvspan(sel - 0.32, sel + 0.32, color=C["orig_pale"], lw=0, zorder=0)

    ax_a.axhline(0.95, color=C["ref"], lw=0.7, ls=(0, (3, 2)), zorder=1)
    ax_a.text(8.4, 0.935, "0.95 threshold", ha="right", va="top", color=C["muted"])
    ax_a.plot(k, stab, color=C["orig"], lw=1.0, marker="o", ms=4.2, mfc=C["orig"], mec="white", mew=0.5, zorder=3)
    ax_a.text(sel, 1.045, f"$k$ = {sel} selected", ha="center", va="bottom", color=C["orig"])
    ax_a.set_ylim(0.60, 1.10)
    ax_a.set_yticks([0.6, 0.7, 0.8, 0.9, 1.0])
    ax_a.set_ylabel("Assignment stability")

    ax_b.errorbar(k, err, yerr=err_sd, color=C["bench"], lw=1.0, marker="o", ms=4.2, mfc=C["bench"],
                  mec="white", mew=0.5, elinewidth=0.7, capsize=0, zorder=3)
    ax_b.text(sel + 0.22, err[i_sel] + 5.0, f"{err[i_sel]:.1f}", ha="left", va="bottom", color=C["muted"])
    ax_b.set_ylabel("Reconstruction error")
    ax_b.set_xlabel("Number of NMF components, $k$")
    ax_b.set_xticks(k)
    ax_b.set_xlim(k.min() - 0.5, k.max() + 0.5)
    ax_b.set_ylim(208, 298)
    fig.align_ylabels([ax_a, ax_b])

    add_letters(fig, [(ax_a, "A", "left"), (ax_b, "B", "left")])
    save(fig, "Fig1_nmf_k_scan")


# ---------------------------------------------------------------------------
# Figure 2. Marker specificity
# ---------------------------------------------------------------------------
STATE_THEMES = {
    "CIRCUIT_STATE_01": "Oxidative stress / Wnt",
    "CIRCUIT_STATE_02": "Interferon / ECM",
    "CIRCUIT_STATE_03": "Dedifferentiation",
    "CIRCUIT_STATE_04": "Protein folding",
    "CIRCUIT_STATE_05": "Ribosome biogenesis",
    "CIRCUIT_STATE_06": "Signaling / secretory",
}


def draw_fig2() -> None:
    markers = pd.read_csv(RAW_DIR / "melanoma_top15_markers.tsv", sep="\t")
    states = sorted(markers["state"].unique())
    top = markers.sort_values(["state", "rank"]).groupby("state").head(10)

    fig, axes = plt.subplots(2, 3, figsize=(7.5, 5.3), sharex=True, layout="constrained")
    for i, (ax, state) in enumerate(zip(axes.flat, states)):
        sub = top[top["state"] == state].sort_values("specificity", ascending=True)
        y = np.arange(len(sub))
        ax.barh(y, sub["specificity"], height=0.62, color=C["orig_mid"], lw=0, zorder=2)
        ax.axvline(2.0, color=C["ref"], lw=0.7, ls=(0, (3, 2)), zorder=3)
        ax.set_yticks(y)
        ax.set_yticklabels(sub["gene"], fontstyle="italic")
        ax.tick_params(axis="y", length=0, pad=2.5)
        ax.set_ylim(-0.6, 10.25)
        ax.set_xlim(0, 6.4)
        ax.set_xticks([0, 2, 4, 6])
        num = state.split("_")[-1]
        ax.set_title(rf"$\mathbf{{STATE\_{num}}}$  {STATE_THEMES[state]}", fontweight="normal")
        if i == 0:
            ax.text(2.12, 9.85, "2× filter", ha="left", va="center", color=C["muted"])
    fig.supxlabel("Specificity ratio (loading in state / mean loading across six states)", fontsize=8.0)
    save(fig, "Fig2_marker_specificity")


# ---------------------------------------------------------------------------
# DeLong helpers (Fig 3A)
# ---------------------------------------------------------------------------
def delong_ci(y_vec: np.ndarray, s_vec: np.ndarray) -> tuple[float, float, float]:
    x1, x0 = s_vec[y_vec == 1], s_vec[y_vec == 0]
    m, n = len(x1), len(x0)
    t = rankdata(np.r_[x1, x0])
    a = float((t[:m].sum() - m * (m + 1) / 2.0) / (m * n))
    v10 = (t[:m] - rankdata(x1)) / n
    v01 = 1.0 - (t[m:] - rankdata(x0)) / m
    se = float(np.sqrt(v10.var(ddof=1) / m + v01.var(ddof=1) / n))
    return a, max(0.0, a - 1.96 * se), min(1.0, a + 1.96 * se)


def strat_delong_ci(df_sub: pd.DataFrame, col: str) -> tuple[float, float, float]:
    num = denom = var_num = 0.0
    for _, g in df_sub.groupby("cohort"):
        yv = g["y"].to_numpy(dtype=int)
        sv = g[col].to_numpy(dtype=float)
        x1, x0 = sv[yv == 1], sv[yv == 0]
        m, n = len(x1), len(x0)
        t = rankdata(np.r_[x1, x0])
        ak = (t[:m].sum() - m * (m + 1) / 2.0) / (m * n)
        v10 = (t[:m] - rankdata(x1)) / n
        v01 = 1.0 - (t[m:] - rankdata(x0)) / m
        vk = v10.var(ddof=1) / m + v01.var(ddof=1) / n
        w = m * n
        num += w * ak
        denom += w
        var_num += (w ** 2) * vk
    est = num / denom
    se = np.sqrt(var_num / (denom ** 2))
    return float(est), float(max(0.0, est - 1.96 * se)), float(min(1.0, est + 1.96 * se))


# ---------------------------------------------------------------------------
# Figure 3. External validation and random-signature nulls
# ---------------------------------------------------------------------------
def draw_fig3() -> None:
    delong = pd.read_csv(SUP_DIR / "results" / "2_per_cohort_delong.csv")
    allsig = pd.read_csv(SUP_DIR / "results" / "2_all_signatures.csv").set_index("sig")
    primary = pd.read_csv(SUP_DIR / "results" / "1_primary.csv").set_index("sig")
    scores_all = pd.read_csv(SUP_DIR / "results" / "scores_all_cohorts.csv")
    main_df = scores_all[scores_all["main"]].copy()
    orig_df = main_df[main_df["cohort"].isin(["GSE78220", "GSE91061"])]
    ext_df = main_df[main_df["cohort"].isin(["Liu2019", "Gide2019_PD1", "Gide2019_combo"])]

    orig_sum = pd.read_csv(RES_DIR / "02_orig_matched_null_summary.csv")
    orig_fixed_null = np.load(RES_DIR / "02_orig_matched_null_arrays.npz")["fixed_20up_10dn_common_strat_R"]
    ext_matched = pd.read_csv(RES_DIR / "02_ext_matched_null_summary.csv").set_index("state")
    ext_fixed_null = np.load(RES_DIR / "05_ext_fixed20x10_null.npz")["fixed_20up_10dn_common_strat_R"]
    orig_matched = orig_sum[orig_sum["null_type"] == "matched_state_size_common"].set_index("state")

    fig = plt.figure(figsize=(7.5, 8.6), layout="constrained")
    sf_a, sf_bc, sf_d = fig.subfigures(3, 1, height_ratios=[3.75, 1.66, 1.70])

    # ---- A: forest plots -------------------------------------------------
    gA = sf_a.add_gridspec(2, 2)
    panels = [
        ("STATE_01", "STATE_01 · primary hypothesis"),
        ("STATE_05", "STATE_05 · primary hypothesis"),
        ("IFNG_ANTIGEN_PRESENTATION", "IFNG / antigen presentation · benchmark"),
        ("HOUSEKEEPING_CONTROL", "Housekeeping · negative control"),
    ]
    col_map = {
        "STATE_01": "CIRCUIT_STATE_01_score",
        "STATE_05": "CIRCUIT_STATE_05_score",
        "IFNG_ANTIGEN_PRESENTATION": "BENCHMARK_IFNG_ANTIGEN_PRESENTATION_score",
        "HOUSEKEEPING_CONTROL": "BENCHMARK_HOUSEKEEPING_CONTROL_score",
    }
    row_labels = [
        "GSE78220 ($n$ = 27)",
        "GSE91061 ($n$ = 49)",
        "Original, stratified",
        "Original, pooled",
        "Liu 2019 ($n$ = 118)",
        "Gide PD-1 ($n$ = 41)",
        "Gide ipi+PD-1 ($n$ = 32)",
        "External, stratified",
    ]
    y_rows = [0, 1, 2, 3, 4.45, 5.45, 6.45, 7.45]
    ax_a_first = None
    for idx, (sig, title) in enumerate(panels):
        r_i, c_i = divmod(idx, 2)
        ax = sf_a.add_subplot(gA[r_i, c_i])
        if ax_a_first is None:
            ax_a_first = ax
        ax.axvline(0.5, color=C["ref"], lw=0.7, ls=(0, (3, 2)), zorder=1)
        ax.plot([0, 1.6], [3.72, 3.72], color=C["rule"], lw=0.6, zorder=1)

        dl = delong[delong["sig"] == sig].set_index("cohort")
        col = col_map[sig]
        o_s = strat_delong_ci(orig_df, col)
        o_p = delong_ci(orig_df["y"].to_numpy(dtype=int), orig_df[col].to_numpy(dtype=float))
        e_s = strat_delong_ci(ext_df, col)
        per = {c: (dl.loc[c, "auroc_R"], dl.loc[c, "lo"], dl.loc[c, "hi"]) for c in dl.index}
        entries = [
            (*per["GSE78220"], "coh_o", "o"),
            (*per["GSE91061"], "coh_o", "s"),
            (*o_s, "sum_o", "D"),
            (*o_p, "pool", "^"),
            (*per["Liu2019"], "coh_e", "o"),
            (*per["Gide2019_PD1"], "coh_e", "s"),
            (*per["Gide2019_combo"], "coh_e", "^"),
            (*e_s, "sum_e", "D"),
        ]
        style = {
            "coh_o": dict(lc=C["orig_light"], lw=0.9, mfc=C["orig_light"], mec=C["orig_light"], ms=3.6, tc=C["muted"]),
            "sum_o": dict(lc=C["orig"], lw=1.6, mfc=C["orig"], mec=C["orig"], ms=4.4, tc=C["orig"]),
            "pool": dict(lc=C["pooled"], lw=1.3, mfc="white", mec=C["pooled"], ms=4.6, tc=C["pooled"]),
            "coh_e": dict(lc=C["ext_light"], lw=0.9, mfc=C["ext_light"], mec=C["ext_light"], ms=3.6, tc=C["muted"]),
            "sum_e": dict(lc=C["ext"], lw=1.6, mfc=C["ext"], mec=C["ext"], ms=4.4, tc=C["ext"]),
        }
        for yv, (a, lo, hi, kind, mk) in zip(y_rows, entries):
            s = style[kind]
            ax.plot([lo, hi], [yv, yv], color=s["lc"], lw=s["lw"], solid_capstyle="butt", zorder=2)
            ax.plot(a, yv, marker=mk, ms=s["ms"], mfc=s["mfc"], mec=s["mec"], mew=1.0, zorder=3)
            ax.text(1.05, yv, f"{a:.3f}", ha="left", va="center", color=s["tc"])
            if kind == "sum_e":
                if sig in primary.index:
                    lab = f"Holm $P$ = {primary.loc[sig, 'holm_p']:.3f}"
                else:
                    lab = f"BH $q$ = {allsig.loc[sig, 'q_new']:.2f}"
                ax.text(1.05, yv + 0.78, lab, ha="left", va="center", color=C["ext"])

        ax.set_yticks(y_rows)
        ax.set_yticklabels(row_labels if c_i == 0 else [])
        ax.tick_params(axis="y", length=0)
        ax.spines["left"].set_visible(False)
        ax.spines["bottom"].set_bounds(0, 1)
        ax.set_xlim(0, 1.62)
        ax.set_xticks([0, 0.25, 0.5, 0.75, 1.0])
        ax.set_xticklabels(["0", "0.25", "0.5", "0.75", "1"])
        ax.set_ylim(8.55, -1.0)
        ax.set_title(title)
        if r_i == 1:
            ax.set_xlabel("AUROC (responder = positive class), 95% CI")
        if idx == 0:
            ax.text(0.47, -0.72, "← higher in NR", ha="right", va="center", color=C["muted"])
            ax.text(0.53, -0.72, "higher in R →", ha="left", va="center", color=C["muted"])

    # ---- B, C: the same fixed 20-up/10-down reference null, same axis -----------------
    gBC = sf_bc.add_gridspec(1, 2)
    bins = np.arange(0.20, 0.7501, 0.0125)

    def null_hist(ax, null, title, observed, color):
        q025, q975 = np.quantile(null, [0.025, 0.975])
        ax.axvspan(q025, q975, color=C["band"], lw=0, zorder=0)
        counts, _, _ = ax.hist(null, bins=bins, color=C["null"], edgecolor="white", lw=0.3, zorder=1)
        top = counts.max() * 1.9
        ax.plot([0.5, 0.5], [0, counts.max() * 1.05], color=C["ref"], lw=0.6, ls=":", zorder=2)
        for val, name, ls, col, ha, tier in observed:
            h = top * tier
            ax.plot([val, val], [0, h], color=col, lw=1.3, ls=ls, zorder=3, solid_capstyle="butt")
            dx = -0.005 if ha == "right" else 0.005
            ax.text(val + dx, h, f"{name}\n{val:.3f}", ha=ha, va="top", color=col, linespacing=1.1)
        handles = [
            Patch(fc=C["null"], ec="none", label="5,000 random 20-up/10-down signatures"),
            Patch(fc=C["band"], ec="none", label=f"Middle 95% of null: {q025:.3f}–{q975:.3f}"),
        ]
        ax.legend(handles=handles, loc="upper left", bbox_to_anchor=(0.0, 1.03), handlelength=1.1)
        ax.set_xlim(0.20, 0.76)
        ax.set_xticks([0.2, 0.3, 0.4, 0.5, 0.6, 0.7])
        ax.set_ylim(0, top)
        ax.set_ylabel("Random signatures")
        ax.set_xlabel("Stratified AUROC")
        ax.set_title(title)

    s_o = orig_matched["obs_strat_R"]
    ax_b = sf_bc.add_subplot(gBC[0, 0])
    null_hist(ax_b, orig_fixed_null, "Original cohorts ($n$ = 76)", [
        (s_o["CIRCUIT_STATE_01"], "STATE_01", "-", C["orig"], "right", 0.74),
        (s_o["CIRCUIT_STATE_05"], "STATE_05", (0, (3, 1.5)), C["orig"], "left", 0.74),
    ], C["orig"])
    s_e = ext_matched["obs_strat_R"]
    ax_c = sf_bc.add_subplot(gBC[0, 1])
    null_hist(ax_c, ext_fixed_null, "External strata ($n$ = 191)", [
        (s_e["CIRCUIT_STATE_01"], "STATE_01", "-", C["ext"], "right", 0.74),
        (s_e["CIRCUIT_STATE_05"], "STATE_05", (0, (3, 1.5)), C["ext"], "left", 0.74),
        (s_e["CIRCUIT_STATE_03"], "STATE_03", (0, (1, 1.2)), C["explor"], "left", 0.47),
    ], C["ext"])

    # ---- D: each state against its own size-matched null -------------------------------
    gD = sf_d.add_gridspec(1, 2)
    order = ["CIRCUIT_STATE_01", "CIRCUIT_STATE_05", "CIRCUIT_STATE_03",
             "CIRCUIT_STATE_02", "CIRCUIT_STATE_04", "CIRCUIT_STATE_06"]
    labels_d = ["STATE_01 (primary)", "STATE_05 (primary)", "STATE_03 (exploratory)",
                "STATE_02", "STATE_04", "STATE_06"]
    ax_d = []
    for j, (title, tab, group_col) in enumerate([
        ("Original cohorts ($n$ = 76)", orig_matched, C["orig"]),
        ("External strata ($n$ = 191)", ext_matched, C["ext"]),
    ]):
        ax = sf_d.add_subplot(gD[0, j])
        ax_d.append(ax)
        ax.axvline(0.5, color=C["ref"], lw=0.6, ls=":", zorder=0)
        for i, st in enumerate(order):
            row = tab.loc[st]
            if j == 0:
                lo, hi, obs, p = row["null_strat_R_q025"], row["null_strat_R_q975"], row["obs_strat_R"], row["p_strat_two"]
            else:
                lo, hi, obs, p = row["null_q025"], row["null_q975"], row["obs_strat_R"], row["p_two"]
            ax.plot([lo, hi], [i, i], color="#DADADA", lw=5.0, solid_capstyle="butt", zorder=1)
            is_primary = st in ("CIRCUIT_STATE_01", "CIRCUIT_STATE_05")
            col = C["explor"] if (j == 1 and st == "CIRCUIT_STATE_03") else group_col
            filled = is_primary or (j == 1 and st == "CIRCUIT_STATE_03")
            ax.plot(obs, i, "o", ms=4.6, mfc=col if filled else "white", mec=col, mew=1.0, zorder=3)
            if j == 1 and st == "CIRCUIT_STATE_03":
                ax.text(0.775, i - 0.2, f"{fmt_p(p)}", ha="left", va="center", color=col)
                ax.text(0.775, i + 0.32, f"Bonferroni {row['p_bonf6']:.3f}", ha="left", va="center", color=col)
            else:
                ax.text(0.775, i, fmt_p(p), ha="left", va="center", color=C["ink"] if is_primary else C["muted"])
        ax.set_yticks(range(len(order)))
        ax.set_yticklabels(labels_d if j == 0 else [])
        ax.tick_params(axis="y", length=0)
        ax.spines["left"].set_visible(False)
        ax.spines["bottom"].set_bounds(0.2, 0.75)
        ax.set_xlim(0.2, 1.0)
        ax.set_xticks([0.2, 0.3, 0.4, 0.5, 0.6, 0.7])
        ax.set_ylim(len(order) - 0.45, -0.6)
        ax.set_xlabel("Stratified AUROC")
        ax.set_title(title)
    header = sf_d.suptitle(
        "Each state against a random null matched to its own up/down gene count "
        "(grey bar, middle 95% of null; dot, observed AUROC)",
        x=0.035, ha="left", fontsize=8.0, fontweight="normal", color=C["muted"])

    add_letters(fig, [
        (ax_a_first, "A", "left"),
        (ax_b, "B", "left"),
        (ax_c, "C", "tight"),
        (ax_d[0], "D", "left", header),
    ])
    save(fig, "Fig3_external_validation_and_null")


# ---------------------------------------------------------------------------
# Figure 4. Multivariable CV, permutation null, leave-one-stratum-out, leave-one-study-out
# ---------------------------------------------------------------------------
SERIES_4 = [
    ("6 states", "raw", "6 CIRCUIT states, raw", C["orig"], C["orig"], "o"),
    ("6 states", "within-cohort z", "6 CIRCUIT states, within-cohort z", "white", C["orig"], "o"),
    ("7 benchmarks", "raw", "7 benchmarks, raw", C["bench"], C["bench"], "s"),
    ("7 benchmarks", "within-cohort z", "7 benchmarks, within-cohort z", "white", C["bench"], "s"),
]


def lollipop(ax, held_keys, tick_labels, lookup, title):
    n = len(held_keys)
    x_base = np.arange(n + 1)
    offsets = [-0.30, -0.10, 0.10, 0.30]
    ax.axvspan(n - 0.5, n + 0.5, color=C["zebra"], lw=0, zorder=0)
    ax.axhline(0.5, color=C["ref"], lw=0.7, ls=(0, (3, 2)), zorder=1)
    for (mod, sc, _lbl, mfc, mec, mk), off in zip(SERIES_4, offsets):
        vals = [lookup(mod, sc, k) for k in held_keys]
        vals.append(float(np.mean(vals)))
        xs = x_base + off
        ax.vlines(xs, 0.5, vals, color=mec, lw=0.8, zorder=2)
        ax.plot(xs, vals, ls="", marker=mk, ms=4.4, mfc=mfc, mec=mec, mew=0.9, zorder=3)
        v = vals[-1]
        if v >= 0.5:
            ax.text(xs[-1], v + 0.018, f"{v:.3f}", rotation=90, ha="center", va="bottom", color=mec)
        else:
            ax.text(xs[-1], v - 0.018, f"{v:.3f}", rotation=90, ha="center", va="top", color=mec)
    ax.set_xticks(x_base)
    ax.set_xticklabels(tick_labels)
    ax.tick_params(axis="x", length=0)
    ax.set_xlim(-0.55, n + 0.55)
    ax.set_ylim(0.22, 0.95)
    ax.set_yticks([0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9])
    ax.set_title(title)


def draw_fig4() -> None:
    cv_df = pd.read_csv(SUP_DIR / "results" / "4_cv.csv")
    loso_stratum = pd.read_csv(RES_DIR / "05_leave_one_stratum_out_check.csv")
    loso_study = pd.read_csv(RES_DIR / "05_figv2_leave_one_study_out.csv")
    cv_null = pd.read_csv(CONF_DIR / "results" / "9_perm_null_matched50.csv")["within50"].to_numpy()

    fig = plt.figure(figsize=(7.5, 6.45), layout="constrained")
    outer = fig.add_gridspec(2, 1, height_ratios=[1.0, 1.12])
    gT = outer[0].subgridspec(1, 2, width_ratios=[1.5, 1.0])
    gB = outer[1].subgridspec(1, 2, width_ratios=[6.4, 5.4])

    # ---- A: repeated CV ---------------------------------------------------
    ax_a = fig.add_subplot(gT[0, 0])
    model_order = [
        ("6 states raw (paper)", "6 CIRCUIT states, raw"),
        ("cohort label only", "Cohort label only"),
        ("6 states within-cohort z", "6 CIRCUIT states, within-cohort z"),
        ("7 benchmarks raw", "7 benchmarks, raw"),
        ("7 benchmarks within-cohort z", "7 benchmarks, within-cohort z"),
    ]
    ax_a.axvline(0.5, color=C["ref"], lw=0.7, ls=(0, (3, 2)), zorder=1)
    for i, (key, _lbl) in enumerate(model_order):
        for set_name, dy, col, mk in [("2 original", -0.17, C["orig"], "o"), ("5 strata", 0.17, C["ext"], "s")]:
            r = cv_df[(cv_df["set"] == set_name) & (cv_df["model"] == key)].iloc[0]
            ax_a.plot([r["lo"], r["hi"]], [i + dy, i + dy], color=col, lw=1.2, solid_capstyle="butt", zorder=2)
            ax_a.plot(r["auroc"], i + dy, marker=mk, ms=4.4, mfc=col, mec="white", mew=0.5, zorder=3)
            ax_a.text(0.825, i + dy, f"{r['auroc']:.3f}", ha="left", va="center", color=col)
    ax_a.set_yticks(range(len(model_order)))
    ax_a.set_yticklabels([lbl for _, lbl in model_order])
    ax_a.tick_params(axis="y", length=0)
    ax_a.spines["left"].set_visible(False)
    ax_a.spines["bottom"].set_bounds(0.35, 0.80)
    ax_a.set_xlim(0.34, 0.90)
    ax_a.set_xticks([0.4, 0.5, 0.6, 0.7, 0.8])
    ax_a.set_ylim(len(model_order) - 0.45, -0.6)
    ax_a.set_xlabel("Cross-validated AUROC (5-fold × 50 repeats; 95% repeat interval)")
    ax_a.set_title("Within-dataset cross-validation", pad=17)
    ax_a.legend(handles=[
        Line2D([], [], color=C["orig"], marker="o", ms=4.4, mec="white", mew=0.5, lw=1.2, label="Original 2 cohorts ($n$ = 76)"),
        Line2D([], [], color=C["ext"], marker="s", ms=4.4, mec="white", mew=0.5, lw=1.2, label="All 5 strata ($n$ = 267)"),
    ], loc="lower left", bbox_to_anchor=(0.0, 1.0), ncol=2, borderaxespad=0.1)

    # ---- B: matched permutation null ----------------------------------------
    ax_b = fig.add_subplot(gT[0, 1])
    obs_cv = float(cv_df[(cv_df["set"] == "2 original") & (cv_df["model"] == "6 states raw (paper)")]["auroc"].iloc[0])
    edges = np.arange(0.42, 0.85, 0.016)
    counts, edges = np.histogram(cv_null, bins=edges)
    centres = (edges[:-1] + edges[1:]) / 2.0
    tail = edges[:-1] >= obs_cv - 1e-12
    ax_b.bar(centres, counts, width=np.diff(edges) * 0.92,
             color=np.where(tail, "#E6A99D", C["null"]), lw=0, zorder=2)
    p_cv = (np.sum(cv_null >= obs_cv) + 1) / (len(cv_null) + 1)
    top = counts.max() * 1.35
    ax_b.plot([cv_null.mean()] * 2, [0, top * 0.80], color=C["bench"], lw=1.0, ls=(0, (3, 2)), zorder=3)
    ax_b.plot([obs_cv] * 2, [0, top * 0.80], color=C["orig"], lw=1.3, zorder=4)
    ax_b.text(cv_null.mean() - 0.008, top * 0.98, f"Null mean\n{cv_null.mean():.3f}", ha="right", va="top",
              color=C["bench"], linespacing=1.1)
    ax_b.text(obs_cv + 0.008, top * 0.98, f"Observed\n{obs_cv:.3f}\n{fmt_p(p_cv)}", ha="left", va="top",
              color=C["orig"], linespacing=1.1)
    ax_b.set_xlim(0.42, 0.85)
    ax_b.set_xticks([0.5, 0.6, 0.7, 0.8])
    ax_b.set_ylim(0, top)
    ax_b.set_xlabel("CV AUROC, permuted labels")
    ax_b.set_ylabel("Permutations (of 1,000)")
    ax_b.set_title("Label permutation ($n$ = 76)", pad=17)

    # ---- C: leave-one-stratum-out; D: leave-one-study-out ------------------------------
    def lk_stratum(mod, sc, k):
        r = loso_stratum[(loso_stratum["model"] == mod) & (loso_stratum["scale"] == sc) & (loso_stratum["heldout"] == k)]
        return float(r["auroc"].iloc[0])

    def lk_study(mod, sc, k):
        r = loso_study[(loso_study["model"] == mod) & (loso_study["scale"] == sc) & (loso_study["heldout_study"] == k)]
        return float(r["auroc_study"].iloc[0])

    ax_c = fig.add_subplot(gB[0, 0])
    lollipop(ax_c, ["GSE78220", "GSE91061", "Liu2019", "Gide2019_PD1", "Gide2019_combo"],
             ["GSE78220\n($n$ = 27)", "GSE91061\n($n$ = 49)", "Liu 2019\n($n$ = 118)",
              "Gide\nPD-1\n($n$ = 41)", "Gide\nipi+PD-1\n($n$ = 32)", "Mean of\n5 strata"],
             lk_stratum, "Leave-one-stratum-out")
    ax_c.set_ylabel("AUROC in held-out data")

    ax_d = fig.add_subplot(gB[0, 1], sharey=ax_c)
    lollipop(ax_d, ["GSE78220", "GSE91061", "Liu2019", "Gide2019"],
             ["GSE78220\n($n$ = 27)", "GSE91061\n($n$ = 49)", "Liu 2019\n($n$ = 118)",
              "Gide 2019,\nboth arms\n($n$ = 73)", "Mean of\n4 studies"],
             lk_study, "Leave-one-study-out (Gide arms held out together)")
    ax_d.tick_params(axis="y", labelleft=True)

    fig.legend(handles=[Line2D([], [], ls="", marker=mk, ms=4.6, mfc=mfc, mec=mec, mew=0.9, label=lbl)
                        for _m, _s, lbl, mfc, mec, mk in SERIES_4],
               loc="outside lower center", ncol=4)

    add_letters(fig, [(ax_a, "A", "left"), (ax_b, "B", "tight"), (ax_c, "C", "left"), (ax_d, "D", "tight")])
    save(fig, "Fig4_multivariable_cv_loco")


# ---------------------------------------------------------------------------
# Figure 5. All 13 signatures and pooling-bias decomposition
# ---------------------------------------------------------------------------
SHORT_LABELS = {
    "STATE_01": "STATE_01 (primary)",
    "STATE_05": "STATE_05 (primary)",
    "STATE_03": "STATE_03 (exploratory)",
    "STATE_02": "STATE_02",
    "STATE_04": "STATE_04",
    "STATE_06": "STATE_06",
    "IFNG_ANTIGEN_PRESENTATION": "IFNG / antigen presentation",
    "TCELL_INFLAMED_GEP": "T-cell-inflamed GEP",
    "CYTOLYTIC_SCORE": "Cytolytic activity",
    "CELL_CYCLE": "Cell cycle",
    "HYPOXIA": "Hypoxia",
    "EMT_TGFB": "EMT / TGF-β",
    "HOUSEKEEPING_CONTROL": "Housekeeping (negative control)",
}


def draw_fig5() -> None:
    delong = pd.read_csv(SUP_DIR / "results" / "2_per_cohort_delong.csv")
    allsig = pd.read_csv(SUP_DIR / "results" / "2_all_signatures.csv").set_index("sig")
    conf = pd.read_csv(SUP_DIR / "results" / "3_confounding.csv")
    smd = pd.read_csv(CONF_DIR / "results" / "5_smd_original.csv", index_col=0)["0"]
    decomp = pd.read_csv(RES_DIR / "02_orig_within_between_decomp.csv").set_index("signature")

    fig = plt.figure(figsize=(7.5, 6.9), layout="constrained")
    outer = fig.add_gridspec(1, 2, width_ratios=[1.2, 1.0])

    # ---- A ------------------------------------------------------------------
    ax_a = fig.add_subplot(outer[0, 0])
    circuit_order = ["STATE_01", "STATE_05", "STATE_03", "STATE_02", "STATE_04", "STATE_06"]
    bench_order = ["IFNG_ANTIGEN_PRESENTATION", "TCELL_INFLAMED_GEP", "CYTOLYTIC_SCORE",
                   "CELL_CYCLE", "HYPOXIA", "EMT_TGFB", "HOUSEKEEPING_CONTROL"]
    rows = ([("hdr", "CIRCUIT states")] + [("sig", s) for s in circuit_order]
            + [("hdr", "Benchmark signatures")] + [("sig", s) for s in bench_order])
    cohort_styles = [
        ("GSE78220", "o", "white", C["orig_mid"], 4.0, "GSE78220 ($n$ = 27)"),
        ("GSE91061", "s", "white", C["orig_mid"], 3.8, "GSE91061 ($n$ = 49)"),
        ("Liu2019", "o", C["ext_light"], C["ext"], 4.0, "Liu 2019 ($n$ = 118)"),
        ("Gide2019_PD1", "s", C["ext_light"], C["ext"], 3.8, "Gide PD-1 ($n$ = 41)"),
        ("Gide2019_combo", "^", C["ext_light"], C["ext"], 4.2, "Gide ipi+PD-1 ($n$ = 32)"),
    ]
    dl_idx = delong.set_index(["sig", "cohort"])
    ax_a.axvline(0.5, color=C["ref"], lw=0.7, ls=(0, (3, 2)), zorder=1)
    zebra_i = 0
    for yy, (kind, key) in enumerate(rows):
        if kind == "hdr":
            zebra_i = 0
            continue
        if zebra_i % 2 == 0:
            ax_a.axhspan(yy - 0.5, yy + 0.5, color=C["zebra"], lw=0, zorder=0)
        zebra_i += 1
        for coh, mk, mfc, mec, ms, _ in cohort_styles:
            ax_a.plot(float(dl_idx.loc[(key, coh), "auroc_R"]), yy, marker=mk, ms=ms, mfc=mfc, mec=mec,
                      mew=0.8, zorder=3)
        ext_s = float(allsig.loc[key, "strat_new"])
        q_ext = float(allsig.loc[key, "q_new"])
        d_col = C["explor"] if key == "STATE_03" else C["ink"]
        ax_a.plot(ext_s, yy, marker="D", ms=4.8, mfc=d_col, mec="white", mew=0.6, zorder=4)
        bold = "bold" if q_ext < 0.05 else "normal"
        ax_a.text(0.94, yy, f"{ext_s:.3f}", ha="left", va="center", color=d_col, fontweight=bold)
        ax_a.text(1.12, yy, f"{q_ext:.3f}" if q_ext < 0.05 else f"{q_ext:.2f}", ha="left", va="center",
                  color=d_col, fontweight=bold)
    ax_a.text(0.94, -0.95, "External\nstratified", ha="left", va="center", color=C["muted"], linespacing=1.05)
    ax_a.text(1.12, -0.95, "BH $q$", ha="left", va="center", color=C["muted"])
    ax_a.set_yticks(range(len(rows)))
    ax_a.set_yticklabels([key if kind == "hdr" else SHORT_LABELS[key] for kind, key in rows])
    for tk, (kind, key) in zip(ax_a.get_yticklabels(), rows):
        if kind == "hdr" or key in ("STATE_01", "STATE_05"):
            tk.set_fontweight("bold")
    ax_a.tick_params(axis="y", length=0)
    ax_a.spines["left"].set_visible(False)
    ax_a.spines["bottom"].set_bounds(0.15, 0.90)
    ax_a.set_xlim(0.15, 1.28)
    ax_a.set_xticks([0.2, 0.4, 0.6, 0.8])
    ax_a.set_ylim(len(rows) - 0.4, -1.4)
    ax_a.set_xlabel("AUROC (responder = positive class)")
    handles_a = [Line2D([], [], ls="", marker=mk, ms=ms, mfc=mfc, mec=mec, mew=0.8, label=lb)
                 for _, mk, mfc, mec, ms, lb in cohort_styles]
    handles_a.append(Line2D([], [], ls="", marker="D", ms=4.8, mfc=C["ink"], mec="white", label="External, stratified"))
    ax_a.legend(handles=handles_a, loc="lower left", bbox_to_anchor=(-0.45, 1.0), ncol=2, borderaxespad=0.1)

    gR = outer[0, 1].subgridspec(2, 1, height_ratios=[1.1, 1.0])

    # ---- B ------------------------------------------------------------------
    ax_b = fig.add_subplot(gR[0])
    conf_o = conf[conf["set"] == "2 original"].set_index("sig")
    names = list(smd.index)
    xs = np.array([float(smd.loc[k]) for k in names])
    ys = np.array([float(conf_o.loc[k, "pooled"] - conf_o.loc[k, "strat"]) for k in names])
    ax_b.axhline(0, color=C["ref"], lw=0.6, ls=":", zorder=1)
    ax_b.axvline(0, color=C["ref"], lw=0.6, ls=":", zorder=1)
    slope, intercept = np.polyfit(xs, ys, 1)
    xl = np.array([-2.75, 0.95])
    ax_b.plot(xl, slope * xl + intercept, color=C["ref"], lw=0.8, ls=(0, (3, 2)), zorder=2)
    r_val = float(np.corrcoef(xs, ys)[0, 1])
    is_c = np.array([n.startswith("STATE_") for n in names])
    ax_b.scatter(xs[is_c], ys[is_c], s=22, color=C["orig"], edgecolors="white", lw=0.5, zorder=3)
    ax_b.scatter(xs[~is_c], ys[~is_c], s=22, marker="s", color=C["bench"], edgecolors="white", lw=0.5, zorder=3)
    for key, txt, (tx, ty), ha in [
        ("HOUSEKEEPING_CONTROL", "Housekeeping", (-2.25, -0.228), "left"),
        ("STATE_05", "STATE_05", (-2.80, -0.062), "left"),
        ("STATE_01", "STATE_01", (-0.62, -0.090), "left"),
    ]:
        i = names.index(key)
        ax_b.annotate(txt, xy=(xs[i], ys[i]), xytext=(tx, ty), ha=ha, va="center", color=C["ink"],
                      arrowprops=dict(arrowstyle="-", color=C["ref"], lw=0.5, shrinkA=0, shrinkB=2.5))
    ax_b.text(-2.80, 0.118, f"$r$ = {r_val:.2f} (13 signatures)", ha="left", va="top", color=C["ink"])
    ax_b.legend(handles=[
        Line2D([], [], ls="", marker="o", ms=4.4, mfc=C["orig"], mec="white", label="CIRCUIT states"),
        Line2D([], [], ls="", marker="s", ms=4.2, mfc=C["bench"], mec="white", label="Benchmarks"),
    ], loc="upper left", bbox_to_anchor=(0.0, 0.88))
    ax_b.set_xlim(-2.9, 1.1)
    ax_b.set_ylim(-0.26, 0.125)
    ax_b.set_xticks([-2, -1, 0, 1])
    ax_b.set_xlabel("Score shift between cohorts, SMD\n(GSE78220 − GSE91061)")
    ax_b.set_ylabel("Pooled − stratified AUROC")
    ax_b.set_title("Original cohorts ($n$ = 76)")

    # ---- C ------------------------------------------------------------------
    ax_c = fig.add_subplot(gR[1])
    keys_c = ["STATE_01", "STATE_05", "IFNG_ANTIGEN_PRESENTATION", "HOUSEKEEPING_CONTROL"]
    lbls_c = ["STATE_01", "STATE_05", "IFNG / AP", "Housekeeping"]
    ax_c.plot([0.5, 0.5], [-0.55, 3.5], color=C["ref"], lw=0.7, ls=(0, (3, 2)), zorder=1)
    for i, k in enumerate(keys_c):
        row = decomp.loc[k]
        w_v, b_v, p_v = row["within_R"], row["between_R"], row["pooled_R"]
        ax_c.plot([min(w_v, b_v), max(w_v, b_v)], [i, i], color=C["rule"], lw=1.4, zorder=2, solid_capstyle="butt")
        ax_c.plot(b_v, i, "s", ms=4.4, mfc="white", mec=C["bench"], mew=1.0, zorder=4)
        ax_c.plot(w_v, i, "o", ms=4.6, mfc=C["orig"], mec=C["orig"], mew=0.8, zorder=4)
        ax_c.plot(p_v, i, "^", ms=5.0, mfc=C["pooled"], mec="white", mew=0.5, zorder=5)
    ax_c.legend(handles=[
        Line2D([], [], ls="", marker="o", ms=4.6, mfc=C["orig"], mec=C["orig"], label="Within-cohort pairs (44.7%)"),
        Line2D([], [], ls="", marker="s", ms=4.4, mfc="white", mec=C["bench"], mew=1.0, label="Between-cohort pairs (55.3%)"),
        Line2D([], [], ls="", marker="^", ms=5.0, mfc=C["pooled"], mec="white", mew=0.5, label="Pooled (all pairs)"),
    ], loc="lower left", bbox_to_anchor=(0.0, 0.0))
    ax_c.set_yticks(range(len(keys_c)))
    ax_c.set_yticklabels(lbls_c)
    ax_c.tick_params(axis="y", length=0)
    ax_c.spines["left"].set_visible(False)
    ax_c.set_xlim(0.08, 0.72)
    ax_c.set_xticks([0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7])
    ax_c.set_ylim(5.35, -0.55)
    ax_c.set_xlabel("AUROC by pair type ($n$ = 76)")
    ax_c.set_title("Pooled AUROC by pair type")

    add_letters(fig, [(ax_a, "A", "left"), (ax_b, "B", "tight"), (ax_c, "C", "tight")])
    save(fig, "Fig5_all_signatures_and_confounding")


# ---------------------------------------------------------------------------
# Figure 6. Simulation, real-data FPR, upstream scRNA-seq study overlap
# ---------------------------------------------------------------------------
def draw_fig6() -> None:
    grid_df = pd.read_csv(CONF_DIR / "results" / "2_null_grid.csv")
    fpr_df = pd.read_csv(RES_DIR / "02_real_random_fpr_all5combos.csv")
    ct_df = pd.read_csv(RES_DIR / "02_scrna_dataset_crosstab.csv", index_col=0)
    eta_df = pd.read_csv(RES_DIR / "02_scrna_dataset_eta2.csv")

    fig, axes = plt.subplots(2, 2, figsize=(7.5, 6.3), layout="constrained",
                             gridspec_kw={"height_ratios": [1.0, 1.0], "width_ratios": [0.92, 1.08]})
    ax_a, ax_b, ax_c, ax_d = axes.flat

    # ---- A: simulation ---------------------------------------------------------
    p27 = grid_df[grid_df["design"] == "paper 27/49"]
    p100 = grid_df[(grid_df["design"] == "100/100") & np.isclose(grid_df["gap"], 0.36)]
    ax_a.plot([-0.1, 3.05], [5.0, 5.0], color=C["ref"], lw=0.7, ls=(0, (3, 2)), zorder=1)
    lines = [
        (p100, "FPR_pooled", C["pooled"], (0, (3, 1.5)), "^", "white", "Pooled, $n$ = 100/100"),
        (p27, "FPR_pooled", C["pooled"], "-", "o", C["pooled"], "Pooled, $n$ = 27/49"),
        (p27, "FPR_strat", C["orig"], "-", "s", C["orig"], "Stratified"),
        (p27, "FPR_zpooled", C["bench"], (0, (3, 1.5)), "D", "white", "z-scored, pooled"),
    ]
    label_y = [100.0, 82.7, 13.0, 1.5]
    for (d, col_name, col, ls, mk, mfc, lbl), ly in zip(lines, label_y):
        yv = d[col_name].to_numpy() * 100
        ax_a.plot(d["shift"], yv, color=col, ls=ls, lw=1.1, marker=mk, ms=3.8, mfc=mfc, mec=col, mew=0.8, zorder=3)
        ax_a.text(3.12, ly, lbl, ha="left", va="center", color=col)
    ax_a.text(2.0, 8.0, "α = 0.05", ha="center", va="bottom", color=C["muted"])
    ax_a.set_xlim(-0.15, 4.45)
    ax_a.spines["bottom"].set_bounds(0, 3)
    ax_a.set_xticks([0, 0.5, 1, 2, 3])
    ax_a.set_xticklabels(["0", "0.5", "1", "2", "3"])
    ax_a.set_ylim(-4, 108)
    ax_a.set_yticks([0, 20, 40, 60, 80, 100])
    ax_a.set_xlabel("Between-cohort score shift (SD)")
    ax_a.set_ylabel("False-positive rate under the null (%)")
    ax_a.set_title("Simulation, no true effect")

    # ---- B: real-data random-signature FPR (horizontal rows: no label clash) ----------
    short_pair = {
        "GSE78220 + GSE91061": "Original 2 cohorts",
        "Liu2019 + Gide2019_PD1": "Liu + Gide PD-1",
        "Liu2019 + Gide2019_combo": "Liu + Gide ipi+PD-1",
        "Gide2019_PD1 + Gide2019_combo": "Gide PD-1 + ipi+PD-1",
        "Liu2019 + Gide2019_PD1 + Gide2019_combo": "All 3 external",
    }
    ax_b.plot([5.0, 5.0], [-0.5, len(fpr_df) - 0.5], color=C["ref"], lw=0.7, ls=(0, (3, 2)), zorder=1)
    for i, (_, r) in enumerate(fpr_df.iterrows()):
        if i % 2 == 0:
            ax_b.axhspan(i - 0.5, i + 0.5, color=C["zebra"], lw=0, zorder=0)
        vp, vs = r["FPR_pooled"] * 100, r["FPR_strat"] * 100
        ax_b.plot(vp, i - 0.17, "o", ms=4.8, mfc=C["pooled"], mec="white", mew=0.5, zorder=3)
        ax_b.plot(vs, i + 0.17, "o", ms=4.8, mfc=C["orig"], mec="white", mew=0.5, zorder=3)
        ax_b.text(vp + 0.55, i - 0.17, f"{vp:.1f}", ha="left", va="center", color=C["pooled"])
        ax_b.text(vs + 0.55, i + 0.17, f"{vs:.1f}", ha="left", va="center", color=C["orig"])
    ax_b.set_yticks(range(len(fpr_df)))
    ax_b.set_yticklabels([short_pair[c] for c in fpr_df["cohorts"]])
    ax_b.get_yticklabels()[0].set_fontweight("bold")
    ax_b.tick_params(axis="y", length=0)
    ax_b.spines["left"].set_visible(False)
    ax_b.set_xlim(0, 22)
    ax_b.set_xticks([0, 5, 10, 15, 20])
    ax_b.set_ylim(len(fpr_df) - 0.5, -1.15)
    ax_b.set_xlabel("False-positive rate (%)")
    ax_b.set_title("Random signatures, real data")
    ax_b.legend(handles=[
        Line2D([], [], ls="", marker="o", ms=4.8, mfc=C["pooled"], mec="white", label="Pooled test"),
        Line2D([], [], ls="", marker="o", ms=4.8, mfc=C["orig"], mec="white", label="Stratified test"),
    ], loc="upper right", bbox_to_anchor=(1.0, 1.02), ncol=2)

    # ---- C: study of origin x dominant state (in-sample overlap) ----------------------
    ds_order = ["Jerby_Arnon_Mel", "Pozniak_Mel", "Tirosh_Mel"]
    ds_labels = ["Jerby-Arnon\n($n$ = 8)", "Pozniak\n($n$ = 28)", "Tirosh\n($n$ = 7)"]
    st_order = ["STATE_01", "STATE_02", "STATE_03", "STATE_04", "STATE_05", "STATE_06"]
    mat = ct_df.loc[ds_order, st_order].to_numpy(dtype=int)
    cmap = LinearSegmentedColormap.from_list("w2b", ["#FFFFFF", C["orig_pale"], C["orig_light"], C["orig"]])
    ax_c.imshow(mat, cmap=cmap, aspect="auto", vmin=0, vmax=16)
    for x in np.arange(-0.5, mat.shape[1], 1.0):
        ax_c.axvline(x, color="white", lw=1.2)
    for y in np.arange(-0.5, mat.shape[0], 1.0):
        ax_c.axhline(y, color="white", lw=1.2)
    for r in range(mat.shape[0]):
        for c in range(mat.shape[1]):
            v = mat[r, c]
            ax_c.text(c, r, str(v), ha="center", va="center", color="white" if v >= 9 else C["ink"])
    for c in range(mat.shape[1]):
        r = int(np.argmax(mat[:, c]))
        ax_c.add_patch(Rectangle((c - 0.45, r - 0.45), 0.9, 0.9, fill=False, ec=C["ink"], lw=0.8, zorder=4))
    n_overlap = int(mat.max(axis=0).sum())
    n_tot = int(mat.sum())
    n_major = int(mat.sum(axis=1).max())
    ax_c.set_xticks(np.arange(len(st_order)))
    ax_c.set_xticklabels([s.split("_")[-1] for s in st_order])
    ax_c.set_yticks(np.arange(len(ds_order)))
    ax_c.set_yticklabels(ds_labels)
    ax_c.tick_params(length=0)
    for sp in ax_c.spines.values():
        sp.set_visible(False)
    ax_c.set_xlabel(f"Dominant NMF state (STATE_0x), {n_tot} discovery samples\n"
                    f"Outlined: modal study; majority baseline {n_major}/{n_tot} "
                    f"({100 * n_major / n_tot:.1f}%)", linespacing=1.3)
    ax_c.set_ylabel("scRNA-seq study of origin")
    ax_c.set_title(f"In-sample overlap: {n_overlap}/{n_tot} ({100 * n_overlap / n_tot:.1f}%)")

    # ---- D: eta^2 -----------------------------------------------------------------
    eta = eta_df.set_index("state").loc[st_order]
    yd = np.arange(len(eta))
    ax_d.barh(yd, eta["eta2"], height=0.6, color=C["orig_light"], lw=0, zorder=2)
    for i, (_, row) in enumerate(eta.iterrows()):
        ax_d.text(row["eta2"] + 0.02, i, f"{row['eta2']:.2f}   {fmt_p(row['perm_p'])}", ha="left", va="center",
                  color=C["ink"])
    ax_d.set_yticks(yd)
    ax_d.set_yticklabels(st_order)
    ax_d.tick_params(axis="y", length=0)
    ax_d.spines["left"].set_visible(False)
    ax_d.spines["bottom"].set_bounds(0, 1)
    ax_d.set_xlim(0, 1.28)
    ax_d.set_xticks([0, 0.25, 0.5, 0.75, 1.0])
    ax_d.set_xticklabels(["0", "0.25", "0.5", "0.75", "1"])
    ax_d.set_ylim(len(eta) - 0.45, -0.6)
    ax_d.set_xlabel("Variance explained by study, η²")
    ax_d.set_title("Study effect on state activity")

    add_letters(fig, [(ax_a, "A", "left"), (ax_b, "B", "tight"), (ax_c, "C", "left"), (ax_d, "D", "tight")])
    save(fig, "Fig6_mechanistic_diagnostics")


def main() -> None:
    draw_fig1()
    draw_fig2()
    draw_fig3()
    draw_fig4()
    draw_fig5()
    draw_fig6()
    out = combine_pdfs()
    print(f"All 6 figures written to {FIG_DIR}; combined: {out.name}")


if __name__ == "__main__":
    main()
