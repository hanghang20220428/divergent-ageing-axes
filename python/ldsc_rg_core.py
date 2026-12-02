"""Shared LD score regression utilities for summary-statistic genetic correlation.

The implementation follows the standard LDSC regression of Z1*Z2 on LD score,
with a 200-block jackknife for the ratio estimate. It is intended for
well-matched European-ancestry summary statistics and HapMap3 SNPs.
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import norm


def load_ld_scores(ld_dir: str | Path, chromosomes: range = range(1, 23)):
    """Load LD scores and the total number of reference SNPs."""
    ld_dir = Path(ld_dir)
    frames = []
    m_total = 0

    for chrom in chromosomes:
        m_file = ld_dir / f"{chrom}.l2.M_5_50"
        ld_file = ld_dir / f"{chrom}.l2.ldscore.gz"
        if not m_file.exists() or not ld_file.exists():
            raise FileNotFoundError(f"Missing LD score files for chromosome {chrom}")

        m_total += int(float(m_file.read_text().strip()))
        frame = pd.read_csv(ld_file, sep=r"\s+", usecols=["SNP", "L2"])
        frames.append(frame)

    ld = pd.concat(frames, ignore_index=True)
    ld = ld.dropna().drop_duplicates("SNP")
    return ld, m_total


def read_sumstats(path: str | Path, no_header: bool = False) -> pd.DataFrame:
    """Read SNP, N and Z columns from a munged summary-statistic file."""
    path = Path(path)
    if no_header:
        data = pd.read_csv(
            path,
            sep="\t",
            header=None,
            names=["SNP", "A1", "A2", "N", "Z"],
            usecols=["SNP", "N", "Z"],
        )
    else:
        data = pd.read_csv(path, usecols=["SNP", "N", "Z"])

    data = data.dropna().drop_duplicates("SNP")
    return data[["SNP", "N", "Z"]]


def _block_betas(y: np.ndarray, ld_score: np.ndarray, blocks: np.ndarray, n_blocks: int):
    weights = 1.0 / np.maximum(ld_score, 1.0)

    def fit(mask):
        x = np.column_stack([np.ones(mask.sum()), ld_score[mask]])
        w = np.sqrt(weights[mask])
        beta, *_ = np.linalg.lstsq(x * w[:, None], y[mask] * w, rcond=None)
        return beta

    full = fit(np.ones(len(y), dtype=bool))
    delete = np.array([fit(blocks != block) for block in range(n_blocks)])
    return full, delete


def _jackknife_ratio(full: float, delete: np.ndarray):
    n = len(delete)
    estimate = n * full - (n - 1) * delete.mean()
    se = np.sqrt((n - 1) / n * ((delete - delete.mean()) ** 2).sum())
    return estimate, se


def estimate_rg(
    exposure: pd.DataFrame,
    outcome: pd.DataFrame,
    ld: pd.DataFrame,
    m_total: int,
    n_blocks: int = 200,
):
    """Estimate genetic correlation between two munged traits."""
    merged = (
        ld.merge(exposure, on="SNP")
        .merge(outcome.rename(columns={"Z": "Z2", "N": "N2"}), on="SNP")
        .dropna()
    )

    if len(merged) < 200_000:
        raise ValueError(f"Too few overlapping SNPs: {len(merged)}")

    n = len(merged)
    blocks = np.arange(n) * n_blocks // n
    ld_score = merged["L2"].to_numpy()
    z1 = merged["Z"].to_numpy()
    z2 = merged["Z2"].to_numpy()
    n1 = float(merged["N"].median())
    n2 = float(merged["N2"].median())

    cross_full, cross_delete = _block_betas(z1 * z2, ld_score, blocks, n_blocks)
    h1_full, h1_delete = _block_betas(z1**2, ld_score, blocks, n_blocks)
    h2_full, h2_delete = _block_betas(z2**2, ld_score, blocks, n_blocks)

    h1 = h1_full[1] * m_total / n1
    h2 = h2_full[1] * m_total / n2
    if h1 <= 0 or h2 <= 0:
        raise ValueError(f"Non-positive SNP heritability: h1={h1:.4f}, h2={h2:.4f}")

    rg = (cross_full[1] * m_total / np.sqrt(n1 * n2)) / np.sqrt(h1 * h2)
    rg_delete = (
        cross_delete[:, 1] * m_total / np.sqrt(n1 * n2)
    ) / np.sqrt(
        np.clip(h1_delete[:, 1] * m_total / n1, 1e-6, None)
        * np.clip(h2_delete[:, 1] * m_total / n2, 1e-6, None)
    )

    rg_estimate, rg_se = _jackknife_ratio(rg, rg_delete)
    z = rg_estimate / rg_se
    p = 2 * norm.sf(abs(z))

    return {
        "n_snp": n,
        "h2_exposure": h1,
        "h2_outcome": h2,
        "rg": rg_estimate,
        "rg_se": rg_se,
        "z": z,
        "p": p,
    }
