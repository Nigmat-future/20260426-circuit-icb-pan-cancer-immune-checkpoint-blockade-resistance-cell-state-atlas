"""Technical audit for PLOS ONE figure specifications (TIFF mode, LZW, DPI, px dimensions, SVG font sizes)."""
from __future__ import annotations

import re
from pathlib import Path

import numpy as np
from PIL import Image

import sys

BASE_DIR = Path(__file__).resolve().parents[1]
# Optional argument: figure folder name under the revision directory (default: figures)
FIG_DIR = BASE_DIR / (sys.argv[1] if len(sys.argv) > 1 else "figures")

STEMS = [
    "Fig1_nmf_k_scan",
    "Fig2_marker_specificity",
    "Fig3_external_validation_and_null",
    "Fig4_multivariable_cv_loco",
    "Fig5_all_signatures_and_confounding",
    "Fig6_mechanistic_diagnostics",
]


def main() -> None:
    all_ok = True
    print(f"{'Stem':36s} | {'TIFF px':12s} | {'Mode':4s} | {'Comp':8s} | {'DPI':9s} | {'MinFont':7s} | {'EdgeClip':9s} | {'Status'}")
    print("-" * 112)
    for stem in STEMS:
        tif = FIG_DIR / f"{stem}.tif"
        svg = FIG_DIR / f"{stem}.svg"
        pdf = FIG_DIR / f"{stem}.pdf"
        png = FIG_DIR / f"{stem}.png"
        missing = [p.suffix for p in (tif, svg, pdf, png) if not p.exists() or p.stat().st_size == 0]
        if missing:
            print(f"{stem:36s} | MISSING {missing}")
            all_ok = False
            continue

        with Image.open(tif) as im:
            w, h = im.size
            mode = im.mode
            comp = str(im.info.get("compression"))
            raw_dpi = im.info.get("dpi", (0, 0))
            dpi = (float(raw_dpi[0]), float(raw_dpi[1]))

        with Image.open(png) as pim:
            arr = np.asarray(pim.convert("RGB"))
            nonwhite = np.any(arr < 250, axis=2)
            ec = (
                int(nonwhite[:3, :].sum()),
                int(nonwhite[-3:, :].sum()),
                int(nonwhite[:, :3].sum()),
                int(nonwhite[:, -3:].sum()),
            )
            edge_str = "/".join(str(x) for x in ec)

        svg_txt = svg.read_text(encoding="utf-8", errors="ignore")
        font_vals = [float(x) for x in re.findall(r"font-size:\s*([0-9.]+)\s*px", svg_txt)]
        font_vals += [float(x) for x in re.findall(r'font-size="([0-9.]+)"', svg_txt)]
        min_font = min(font_vals) if font_vals else float("nan")
        max_font = max(font_vals) if font_vals else float("nan")

        bad_reasons = []
        if mode != "RGB":
            bad_reasons.append(f"mode={mode}")
        if comp != "tiff_lzw":
            bad_reasons.append(f"comp={comp}")
        if not (789 <= w <= 2250):
            bad_reasons.append(f"width={w}")
        if h > 2625:
            bad_reasons.append(f"height={h}")
        if abs(dpi[0] - 300) > 1 or abs(dpi[1] - 300) > 1:
            bad_reasons.append(f"dpi={dpi}")
        if min_font < 7.99:
            bad_reasons.append(f"min_font={min_font}")
        if any(v > 0 for v in ec):
            bad_reasons.append(f"edge_clip={edge_str}")

        status = "PASS" if not bad_reasons else "FAIL: " + ",".join(bad_reasons)
        if bad_reasons:
            all_ok = False
        print(f"{stem:36s} | {w:4d}x{h:<7d} | {mode:4s} | {comp:8s} | {dpi[0]:3.0f}x{dpi[1]:<5.0f} | {min_font:4.1f}-{max_font:<4.1f} | {edge_str:9s} | {status}")

    if not all_ok:
        raise SystemExit(1)
    print("\nALL 6 FIGURES PASSED PLOS ONE TECHNICAL AUDIT.")


if __name__ == "__main__":
    main()
