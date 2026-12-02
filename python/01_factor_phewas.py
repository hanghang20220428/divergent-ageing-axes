"""Phenome-wide association of the ageing factors.

For each factor, selects the top independent loci (1 Mb window), lifts the
lead SNP to GRCh38 through Ensembl, and queries Open Targets credible sets.
The output is a descriptive trait profile, not a formal enrichment test.
"""

from __future__ import annotations

import sys
import time
from pathlib import Path

import pandas as pd
import requests

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from config import config as cfg

OT_URL = "https://api.platform.opentargets.org/api/v4/graphql"
ENSEMBL_URL = "https://rest.ensembl.org/variation/human/"


def top_loci(path: Path, n: int = 15, window: int = 1_000_000) -> pd.DataFrame:
    data = pd.read_csv(path)
    z_col = "Z" if "Z" in data.columns else "Z_Estimate"
    data = data.dropna(subset=["SNP", "CHR", "BP", z_col]).copy()
    data["absZ"] = data[z_col].abs()
    data = data.sort_values("absZ", ascending=False)

    keep = []
    for _, row in data.iterrows():
        if all(
            not (row["CHR"] == item["CHR"] and abs(row["BP"] - item["BP"]) < window)
            for item in keep
        ):
            keep.append(row)
        if len(keep) >= n:
            break

    return pd.DataFrame(keep)[["SNP", "CHR", "BP", "absZ"]]


def ensembl_hg38(rsid: str):
    response = requests.get(
        ENSEMBL_URL + rsid,
        headers={"Accept": "application/json"},
        timeout=30,
    )
    response.raise_for_status()
    mappings = response.json().get("mappings", [])

    for mapping in mappings:
        if mapping.get("assembly_name") == "GRCh38":
            chrom, pos = mapping["location"].split(":")[0:2]
            pos = pos.split("-")[0]
            alleles = mapping.get("allele_string", "").split("/")
            if len(alleles) >= 2:
                return chrom, pos, alleles

    return None


def open_targets_traits(variant_id: str):
    query = """
    query($id: String!) {
      variant(variantId: $id) {
        credibleSets(page: {index: 0, size: 25}) {
          count
          rows { study { traitFromSource } }
        }
      }
    }
    """
    response = requests.post(
        OT_URL,
        json={"query": query, "variables": {"id": variant_id}},
        timeout=40,
    )
    response.raise_for_status()
    payload = response.json()["data"]["variant"]["credibleSets"]
    traits = [row["study"]["traitFromSource"] for row in payload["rows"]]
    return payload["count"], traits


def main() -> None:
    loci = {}
    for factor, path in cfg.FACTOR_GWAS.items():
        if path.exists():
            loci[factor] = top_loci(path)
            print(f"{factor}: {len(loci[factor])} independent loci")

    if cfg.FC_LOCI_FILE.exists():
        fc = pd.read_csv(cfg.FC_LOCI_FILE)
        if {"SNP", "CHR", "BP", "Z"}.issubset(fc.columns):
            loci["F_C"] = fc[["SNP", "CHR", "BP", "Z"]].rename(columns={"Z": "absZ"})
            loci["F_C"]["absZ"] = loci["F_C"]["absZ"].abs()
            print(f"F_C: {len(loci['F_C'])} preselected loci")

    rows = []
    for factor, frame in loci.items():
        print(f"Querying {factor}")
        for _, row in frame.iterrows():
            try:
                mapping = ensembl_hg38(row["SNP"])
            except requests.RequestException:
                mapping = None
            time.sleep(0.12)

            if mapping is None:
                continue

            chrom, pos, alleles = mapping
            variant_id = f"{chrom}_{pos}_{alleles[0]}_{alleles[1]}"

            try:
                count, traits = open_targets_traits(variant_id)
            except requests.RequestException:
                count, traits = None, []
            time.sleep(0.25)

            rows.append({
                "factor": factor,
                "SNP": row["SNP"],
                "absZ": round(float(row["absZ"]), 2),
                "hg38_variant": variant_id,
                "n_study": count,
                "traits": "; ".join(traits[:10]),
            })

    cfg.RESULTS.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(rows).to_csv(cfg.PHWAS_OUT, index=False)
    print(f"Written: {cfg.PHWAS_OUT}")


if __name__ == "__main__":
    main()
