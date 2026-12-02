"""Smoking negative control.

Estimates the genetic correlation between smoking initiation age and each
ageing phenotype. A near-zero correlation for the clock arm indicates that the
clock-cancer signal is not explained by smoking.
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
    smoking = read_sumstats(cfg.SMOKING_FILE)

    rows = []
    for trait in cfg.AGING_TRAITS:
        file = cfg.AGING_MUNGED / f"{trait}_munged.csv"
        if not file.exists():
            print(f"Skipping {trait}: missing {file}")
            continue

        aging = read_sumstats(file)
        try:
            result = estimate_rg(smoking, aging, ld, m_total)
        except ValueError as error:
            print(f"Skipping {trait}: {error}")
            continue

        rows.append({"trait": trait, **result})
        print(
            f"smoking x {trait:9s} "
            f"rg={result['rg']:+.3f} (se {result['rg_se']:.3f}) "
            f"p={result['p']:.3g}"
        )

    cfg.RESULTS.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(rows).to_csv(cfg.SMOKING_OUT, index=False)
    print(f"Written: {cfg.SMOKING_OUT}")


if __name__ == "__main__":
    main()
