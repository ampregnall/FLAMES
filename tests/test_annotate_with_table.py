"""Runs `FLAMES.py annotate` on the example loci with a VEP table.

The annotation datasets are a large download, so those steps do nothing here.
"""

import sys
from pathlib import Path

import pandas as pd
import pytest

ROOT = Path(__file__).parents[1]
sys.path.insert(0, str(ROOT))

import annotate  # noqa: E402
import FLAMES  # noqa: E402

EXAMPLE = ROOT / "example_data"
DATASET_STEPS = [
    "get_eqtlgen_eQTLs", "get_GTEX_eQTLs", "get_QTL_catalog", "get_HACER",
    "get_CICERO", "get_jung_HiC", "get_javierre_HiC", "get_ABC_EP",
    "get_ABC_CRISPR", "get_F5", "get_Genehancer", "get_RoadmapEpi",
    "get_EpiMap", "get_Promoters",
]  # fmt: skip


@pytest.fixture
def run(tmp_path, monkeypatch):
    def genes_unchanged(*args):
        return next(a for a in args if isinstance(a, pd.DataFrame) and "ensg" in a)

    def no_api(*args, **kwargs):
        raise AssertionError("FLAMES called an API")

    for name in DATASET_STEPS:
        monkeypatch.setattr(annotate, name, genes_unchanged)
    monkeypatch.setattr(annotate.Query_api, "query_VEP", no_api)
    monkeypatch.setattr(annotate.Query_api, "query_CADD", no_api)
    monkeypatch.chdir(tmp_path)

    def _run(table_rows):
        index = pd.read_csv(EXAMPLE / "indexfile.txt", sep="\t")
        index["Filename"] = [str(EXAMPLE / f) for f in index["Filename"]]
        index.to_csv("index.txt", sep="\t", index=False)
        header = "#Uploaded_variation\tGene\tIMPACT\tCADD_PHRED"
        Path("vep.tab").write_text("\n".join(["## VEP", header, *table_rows]) + "\n")
        FLAMES.functional_annotation([
            "-a", "unused", "-p", str(EXAMPLE / "PoPS.preds"),
            "-m", str(EXAMPLE / "magma.genes.out"),
            "-mt", str(EXAMPLE / "magma_exp_gtex_v8_ts_avg_log2TPM.txt.gsa.out"),
            "-g", str(EXAMPLE / "genes.txt"), "-id", "index.txt",
            "--credset_95", "False", "--variant_annotations", "vep.tab",
        ])  # fmt: skip
        return pd.read_csv("index.txt", sep="\t").set_index("GenomicLocus")

    return _run


def credible_set_rows(skip=()):
    for path in sorted((EXAMPLE / "locus_files").iterdir()):
        for variant in pd.read_csv(path, sep=r"\s+", comment="#")["cred1"]:
            if variant not in skip:
                yield f"{variant.replace('_', ':')}\tENSG00000166949\tMODERATE\t10"


def test_locus_is_annotated_when_a_variant_is_missing(run):
    index = run(list(credible_set_rows(skip=["8:25267103:A_G"])))
    assert index["annotation_success"].all(), index["annotation_failure_reason"]
    assert index["n_not_annotated"].tolist() == [1, 0, 0, 0]
    assert index["n_without_CADD"].tolist() == [0, 0, 0, 0]
    assert index.loc[1, "n_variants"] > 1

    smad3 = pd.read_csv(index.loc[3, "Annotfiles"], sep="\t").set_index("symbol")
    assert smad3.loc["SMAD3", "VEP_max"] == pytest.approx(0.992908 * 0.6)
    assert smad3.loc["SMAD3", "CADD_sum"] == pytest.approx(0.992908 * 10)
    assert smad3.loc["IQCH", "CADD_sum"] == 0


def test_fails_if_the_files_do_not_belong_together(run):
    with pytest.raises(ValueError, match="None of the"):
        run(["1:1:A:G\tENSG00000166949\tLOW\t1"])
