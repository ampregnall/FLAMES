import logging

import pandas as pd
import pytest

from flames.variant_annotations import VariantAnnotations, variant_key

# Two consequences for GENE1, so the worst one should be used
TABLE = """\
## ENSEMBL VARIANT EFFECT PREDICTOR
#Uploaded_variation\tGene\tConsequence\tIMPACT\tCADD_PHRED
1:100:A:G\tENSG1\tmissense_variant\tMODERATE\t20
1:100:A:G\tENSG1\tintron_variant\tMODIFIER\t20
1:100:A:G\tENSG2\tupstream_gene_variant\tMODIFIER\t20
1:200:C:T\tENSG1\tsynonymous_variant\tLOW\t5
1:300:A:AT\tENSG2\tintron_variant\tMODIFIER\t-
1:400:G:A\t-\tintergenic_variant\tMODIFIER\t1.5
"""


def credset(*variants):
    rows = [(*v.split(":"), pip) for v, pip in variants]
    creds = pd.DataFrame(rows, columns=["chr", "pos", "a1", "a2", "prob1"])
    return creds.astype({"chr": int, "pos": int})


@pytest.fixture
def genes():
    return pd.DataFrame({"ensg": ["ENSG1", "ENSG2", "ENSG3"]})


@pytest.fixture
def annotations(tmp_path):
    path = tmp_path / "vep.tab"
    path.write_text(TABLE)
    return VariantAnnotations(str(path))


@pytest.mark.parametrize(
    "variant", ["1:100:A:G", "chr1:100:a:g", "1:100:A_G", "1_100_A_G"]
)
def test_variant_key(variant):
    assert variant_key(variant) == "1:100:A:G"


def test_x_chromosome_matches_flames_numbering():
    assert variant_key("chrX:5:A:G") == "23:5:A:G"


def test_scores_use_worst_consequence_per_gene(annotations, genes):
    creds = credset(("1:100:A:G", 0.5), ("1:200:C:T", 0.3), ("1:400:G:A", 0.2))
    out = annotations.add_VEP_and_CADD(creds, genes, "prob1", "locus").set_index("ensg")
    assert out.loc["ENSG1", "VEP_sum"] == pytest.approx(0.5 * 0.6 + 0.3 * 0.4)
    assert out.loc["ENSG1", "VEP_max"] == pytest.approx(0.5 * 0.6)
    assert out.loc["ENSG2", "VEP_sum"] == pytest.approx(0.5 * 0.1)
    assert out.loc["ENSG3", "VEP_sum"] == 0
    assert creds["CADD"].tolist() == [20, 5, 1.5]


def test_alleles_match_in_either_order(annotations, genes):
    creds = credset(("1:100:G:A", 1.0))
    out = annotations.add_VEP_and_CADD(creds, genes, "prob1", "locus").set_index("ensg")
    assert out.loc["ENSG1", "VEP_max"] == pytest.approx(0.6)
    assert creds["CADD"].tolist() == [20]


def test_different_alleles_at_a_position_do_not_match(annotations, genes):
    annotations.add_VEP_and_CADD(credset(("1:100:A:C", 1.0)), genes, "prob1", "locus")
    assert annotations.counts["locus"]["n_not_annotated"] == 1


def test_missing_variants_are_logged_and_the_rest_are_used(annotations, genes, caplog):
    creds = credset(("1:100:A:G", 0.5), ("1:999:C:T", 0.25), ("1:300:A:AT", 0.25))
    with caplog.at_level(logging.INFO):
        out = annotations.add_VEP_and_CADD(creds, genes, "prob1", "locus_1")
        annotations.log_summary()
    assert len(creds) == 3  # Other annotations still use the missing variant
    assert creds["CADD"].tolist() == [20, 0, 0]
    assert out.set_index("ensg").loc["ENSG1", "VEP_max"] == pytest.approx(0.3)
    assert annotations.counts["locus_1"] == {
        "n_variants": 3,
        "n_not_annotated": 1,
        "n_without_CADD": 1,
    }
    assert "locus_1: 1/3 variants (total PIP 0.25) aren't in the annotation" in caplog.text
    assert "1:999:C:T" in caplog.text
    assert "1/3 variants (1 of them indels" in caplog.text
    assert "1 loci: 3 variants, 1 not in the annotation file" in caplog.text


def test_long_lists_of_missing_variants_are_shortened(annotations, genes, caplog):
    creds = credset(*[(f"2:{i}:A:G", 0.01) for i in range(1, 13)])
    annotations.add_VEP_and_CADD(creds, genes, "prob1", "locus")
    assert "2:10:A:G, and 2 more" in caplog.text


def test_a_locus_with_no_matches_still_gets_scores(annotations, genes):
    annotations.add_VEP_and_CADD(credset(("1:100:A:G", 1.0)), genes, "prob1", "a")
    out = annotations.add_VEP_and_CADD(credset(("2:5:A:G", 1.0)), genes, "prob1", "b")
    assert out["VEP_sum"].tolist() == [0, 0, 0]
    annotations.log_summary()


def test_fails_if_no_variant_matches(annotations, genes):
    annotations.add_VEP_and_CADD(credset(("2:5:A:G", 1.0)), genes, "prob1", "locus")
    with pytest.raises(ValueError, match="None of the 1 credible set variants"):
        annotations.log_summary()


def test_missing_column_is_an_error(tmp_path):
    path = tmp_path / "vep.tab"
    path.write_text("## VEP\n#Uploaded_variation\tSYMBOL\tIMPACT\n1:1:A:G\tX\tLOW\n")
    with pytest.raises(ValueError, match="no Gene, CADD_PHRED column"):
        VariantAnnotations(str(path))
