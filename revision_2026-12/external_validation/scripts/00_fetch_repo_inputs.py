"""Download the frozen signatures, scoring code and original-cohort scores from commit d59b20d
into external_validation/data_raw/repo/. These files are the inputs that were frozen before
the external cohorts were scored."""
from pathlib import Path
from urllib.request import urlretrieve

COMMIT = "d59b20d2312e3c39b39104c191257469fd127117"
BASE = ("https://raw.githubusercontent.com/Nigmat-future/"
        "20260426-circuit-icb-pan-cancer-immune-checkpoint-blockade-resistance-cell-state-atlas/" + COMMIT + "/")
FILES = {
    "state_signatures.yml": "results/tables/melanoma_only/melanoma_state_signatures.yml",
    "benchmark_signatures.yml": "config/benchmark_signatures.yml",
    "signature.py": "src/circuit_icb/signature.py",
    "melanoma_all_scores.tsv": "results/tables/melanoma_only/melanoma_all_scores.tsv",
}

out = Path(__file__).resolve().parents[1] / "data_raw" / "repo"
out.mkdir(parents=True, exist_ok=True)
for name, path in FILES.items():
    urlretrieve(BASE + path, out / name)
    print("downloaded", name)
(out / "COMMIT.txt").write_text(COMMIT + "\n", encoding="utf-8")
