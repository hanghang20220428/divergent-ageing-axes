"""Blood-cell negative control.

Estimates genetic correlations between six blood-cell traits and eight ageing
phenotypes. The analysis separates locus-level pleiotropy from genome-wide
architecture overlap.
"""

from __future__ import annotations

import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from config import config as cfg
from python.ldsc_rg_core import estimate_rg, load_ld_scores, read_sumstats


def main() -> None:
    ld, m_total = load_ld_scores(cfg.LD_DIR)

    aging = {}
    for trait in cfg.AGING_TRAITS:
        file = cfg.AGING_MUNGED / f"{trait}_munged.csv"
        if file.exists():
            aging[trait] = read_sumstats(file)

    rows = []
    for blood in cfg.BLOOD_TRAITS:
        file = cfg.BLOOD_MUNGED / f"{blood}_munged.tsv"
        if not file.exists():
            print(f"Skipping {blood}: missing {file}")
            continue

        blood_stats = read_sumstats(file, no_header=True)
        for trait, aging_stats in aging.items():
            try:
                result = estimate_rg(blood_stats, aging_stats, ld, m_total)
            except ValueError as error:
                print(f"Skipping {blood} x {trait}: {error}")
                continue

            rows.append({"blood": blood, "aging": trait, **result})
            print(
                f"{blood:3s} x {trait:9s} "
                f"rg={result['rg']:+.3f} (se {result['rg_se']:.3f}) "
                f"p={result['p']:.2g}"
            )

    cfg.RESULTS.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(rows).to_csv(cfg.BLOOD_OUT, index=False)
    print(f"Written: {cfg.BLOOD_OUT}")


if __name__ == "__main__":
    main()
