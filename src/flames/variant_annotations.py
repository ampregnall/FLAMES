"""VEP and CADD annotations that were made before running FLAMES.

The file is VEP's --tab output, with at least these fields:
Uploaded_variation, Gene, IMPACT, and CADD_PHRED (from VEP's CADD plugin).
Run VEP without --pick, because FLAMES needs the consequences for every gene.
"""

from __future__ import annotations

import logging
import re

import pandas as pd

log = logging.getLogger(__name__)

REQUIRED_COLUMNS = ["Uploaded_variation", "Gene", "IMPACT", "CADD_PHRED"]
IMPACT_WEIGHTS = {"HIGH": 1, "MODERATE": 0.6, "LOW": 0.4, "MODIFIER": 0.1}
MAX_IDS_IN_LOG = 10


def variant_key(variant: str) -> str:
    """chrX:100:a_t -> 23:100:A:T"""
    chrom, pos, a1, a2 = re.split(r"[:_]", variant)
    chrom = re.sub("^chr", "", chrom, flags=re.IGNORECASE).upper()
    return f"{'23' if chrom == 'X' else chrom}:{pos}:{a1.upper()}:{a2.upper()}"


class VariantAnnotations:
    def __init__(self, path: str):
        with open(path) as f:
            skip = 0
            for line in f:
                if not line.startswith("##"):
                    break
                skip += 1
            else:
                raise ValueError(f"{path} has no header line")
        names = line.rstrip("\n").lstrip("#").split("\t")
        absent = [c for c in REQUIRED_COLUMNS if c not in names]
        if absent:
            raise ValueError(
                f"{path} has no {', '.join(absent)} column. Run VEP with --tab, "
                f"--plugin CADD, and --fields {','.join(REQUIRED_COLUMNS)}"
            )
        table = pd.read_csv(
            path,
            sep="\t",
            skiprows=skip + 1,
            names=names,
            usecols=REQUIRED_COLUMNS,
            dtype=str,
            na_values=["-"],
            keep_default_na=False,
        )
        ids = table["Uploaded_variation"].drop_duplicates()
        table["key"] = table["Uploaded_variation"].map(
            dict(zip(ids, ids.map(variant_key)))
        )
        self.path = path
        self.variants = set(table["key"])
        self.cadd = (
            table.dropna(subset=["CADD_PHRED"])
            .astype({"CADD_PHRED": float})
            .groupby("key")["CADD_PHRED"]
            .max()
            .to_dict()
        )
        table["weight"] = table["IMPACT"].map(IMPACT_WEIGHTS)
        # The worst consequence of each variant for each gene
        self.impacts = (
            table.dropna(subset=["Gene", "weight"])
            .groupby(["key", "Gene"])["weight"]
            .max()
            .reset_index()
        )
        # One row of counts for each credible set
        self.counts: dict[str, dict[str, int]] = {}
        log.info("Read annotations of %d variants from %s", len(self.variants), path)

    def _find(self, row: pd.Series) -> str | None:
        """The variant's key in the file, with its alleles in either order."""
        for a1, a2 in ((row["a1"], row["a2"]), (row["a2"], row["a1"])):
            key = variant_key(f"{row['chr']}:{row['pos']}:{a1}:{a2}")
            if key in self.variants:
                return key
        return None

    def add_VEP_and_CADD(
        self, creds: pd.DataFrame, genes: pd.DataFrame, prob_col: str, name: str
    ) -> pd.DataFrame:
        """Add VEP_sum and VEP_max to genes, and a CADD column to creds.

        Variants that aren't in the file, or have no CADD score, count as 0.
        They're logged, and the locus keeps them for FLAMES' other annotations.
        """
        keys = creds.apply(self._find, axis=1)
        missing = keys.isna()
        creds["CADD"] = keys.map(self.cadd).astype(float)
        no_cadd = creds["CADD"].isna() & ~missing
        creds["CADD"] = creds["CADD"].fillna(0.0)
        self._log_missing(creds, missing, no_cadd, prob_col, name)

        hits = pd.DataFrame({"key": keys, "pip": creds[prob_col].astype(float)}).merge(
            self.impacts, on="key"
        )
        hits["weighted"] = hits["pip"] * hits["weight"]
        scores = (
            hits.groupby("Gene")["weighted"]
            .agg(VEP_sum="sum", VEP_max="max")
            .rename_axis("ensg")
            .reset_index()
        )
        genes = genes.merge(scores, on="ensg", how="left")
        return genes.fillna(0)

    def _log_missing(self, creds, missing, no_cadd, prob_col, name) -> None:
        indel = (creds["a1"].str.len() > 1) | (creds["a2"].str.len() > 1)
        self.counts[name] = {
            "n_variants": len(creds),
            "n_not_annotated": int(missing.sum()),
            "n_without_CADD": int(no_cadd.sum()),
        }
        if missing.any():
            ids = (
                creds.loc[missing, ["chr", "pos", "a1", "a2"]]
                .astype(str)
                .agg(":".join, axis=1)
                .tolist()
            )
            shown = ", ".join(ids[:MAX_IDS_IN_LOG])
            if len(ids) > MAX_IDS_IN_LOG:
                shown += f", and {len(ids) - MAX_IDS_IN_LOG} more"
            log.warning(
                "%s: %d/%d variants (total PIP %.3g) aren't in the annotation file, "
                "so they don't count towards VEP or CADD: %s",
                name,
                len(ids),
                len(creds),
                creds.loc[missing, prob_col].sum(),
                shown,
            )
        if no_cadd.any():
            log.warning(
                "%s: %d/%d variants (%d of them indels, total PIP %.3g) have no CADD "
                "score, so they don't count towards CADD",
                name,
                no_cadd.sum(),
                len(creds),
                (no_cadd & indel).sum(),
                creds.loc[no_cadd, prob_col].sum(),
            )

    def log_summary(self) -> None:
        """Log the totals. Fail if nothing matched, which means a wrong file."""
        if not self.counts:
            return
        total = pd.DataFrame(self.counts.values())
        n, n_missing, n_no_cadd = total.sum()
        log.info(
            "Annotation totals over %d loci: %d variants, %d not in the annotation file "
            "(%d loci affected), %d more without a CADD score",
            len(total),
            n,
            n_missing,
            (total["n_not_annotated"] > 0).sum(),
            n_no_cadd,
        )
        if n_missing == n:
            raise ValueError(
                f"None of the {n} credible set variants are in {self.path}. Check that "
                "its IDs are chr:pos:ref:alt, and that both files use the same build"
            )
