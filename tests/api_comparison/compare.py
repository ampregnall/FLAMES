#!/usr/bin/env python3
"""Compare FLAMES' VEP and CADD scores from the live APIs and from a VEP table.

Both use FLAMES' own functions. See README.md in this folder.
"""

import argparse
import logging
import sys
import time
from pathlib import Path

import pandas as pd
import requests

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1]))

import annotate  # noqa: E402
from flames.variant_annotations import VariantAnnotations  # noqa: E402

SCORES = ["VEP_sum", "VEP_max", "CADD_sum", "CADD_max"]
FLANK = 100_000  # Genes this close to the credible set are scored
PROB = "prob1"


def get_genes(creds: pd.DataFrame) -> pd.DataFrame:
    """The genes around a credible set, from Ensembl."""
    start, end = max(1, creds["pos"].min() - FLANK), creds["pos"].max() + FLANK
    response = requests.get(
        "https://rest.ensembl.org/overlap/region/human/"
        f"{creds['chr'].iloc[0]}:{start}-{end}?feature=gene",
        headers={"Accept": "application/json"},
        timeout=60,
    )
    response.raise_for_status()
    return pd.DataFrame(
        [
            {
                "ensg": g["id"],
                "symbol": g.get("external_name", ""),
                "start": g["start"],
                "end": g["end"],
            }
            for g in response.json()
        ]
    )


def get_api_release() -> int:
    """The Ensembl release that the VEP API uses now."""
    response = requests.get(
        "https://rest.ensembl.org/info/data",
        headers={"Accept": "application/json"},
        timeout=60,
    )
    response.raise_for_status()
    return max(response.json()["releases"])


def score_with_apis(creds: pd.DataFrame, genes: pd.DataFrame) -> pd.DataFrame:
    scored = annotate.get_VEP(creds, genes, PROB, "GRCH38")
    if isinstance(scored, str):
        raise RuntimeError(scored)
    scored = annotate.get_CADD(creds, scored, PROB, "GRCH38")
    # get_VEP repeats a gene for each of its variants. annotate_credset drops them too
    return scored.drop_duplicates(subset=["ensg", "symbol"], keep="first")


def score_with_table(creds, genes, annotations, name) -> pd.DataFrame:
    scored = annotations.add_VEP_and_CADD(creds, genes, PROB, name)
    annotate.add_CADD_per_gene(creds, scored, PROB)
    return scored


def main() -> int:
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument("--table", type=Path, default=HERE / "vep.tab", help="VEP's --tab output")
    parser.add_argument("--loci", type=Path, default=HERE / "loci", help="folder of credible sets")
    parser.add_argument("--output", type=Path, default=Path("api_comparison.csv"))
    parser.add_argument("--tolerance", type=float, default=1e-6)
    args = parser.parse_args()
    logging.basicConfig(level=logging.INFO, format="%(levelname)s: %(message)s")

    print(f"The VEP API uses Ensembl {get_api_release()}")
    annotations = VariantAnnotations(str(args.table))
    results, skipped = [], []
    n_variants = api_time = table_time = 0
    for path in sorted(args.loci.glob("*.tsv")):
        creds = pd.read_csv(path, sep="\t")
        # A missing variant counts as 0 in the table, so it would look like a difference
        n_missing = creds.apply(annotations._find, axis=1).isna().sum()
        if n_missing:
            skipped.append(f"{path.stem} ({n_missing}/{len(creds)} variants not in the table)")
            continue
        genes = get_genes(creds)
        start = time.perf_counter()
        api = score_with_apis(creds.copy(), genes.copy())
        middle = time.perf_counter()
        table = score_with_table(creds.copy(), genes.copy(), annotations, path.stem)
        api_time += middle - start
        table_time += time.perf_counter() - middle
        n_variants += len(creds)
        both = api[["ensg", "symbol", *SCORES]].merge(
            table[["ensg", *SCORES]], on="ensg", suffixes=("_api", "_table"), validate="1:1"
        )
        both.insert(0, "locus", path.stem)
        results.append(both)
        print(f"{path.stem}: {len(creds)} variants, {len(genes)} genes", flush=True)

    for locus in skipped:
        print(f"SKIPPED {locus}")
    if not results:
        print("No locus could be compared")
        return 1

    result = pd.concat(results, ignore_index=True)
    result.to_csv(args.output, index=False)
    print(f"\n{len(results)} loci, {n_variants} variants, {len(result)} genes")
    print(f"APIs: {api_time:.1f} s. Table: {table_time:.2f} s (without running VEP)\n")
    differs = pd.Series(False, index=result.index)
    for score in SCORES:
        api, table = result[f"{score}_api"], result[f"{score}_table"]
        # Written this way round so that a missing score counts as a difference
        different = ~((api - table).abs() <= args.tolerance)
        differs |= different
        print(
            f"{score}: {(api > 0).sum()} genes above 0, {different.sum()} differ, "
            f"largest difference {(api - table).abs().max():.2g}"
        )
    if differs.any():
        print(f"\nDIFFERENT\n{result[differs].to_string(index=False)}")
        return 1
    print("\nIDENTICAL" + (f" ({len(skipped)} loci skipped)" if skipped else ""))
    return 0


if __name__ == "__main__":
    sys.exit(main())
