import pytest

from flames.liftover import _ucsc_chrom


@pytest.mark.parametrize(
    ("chrom", "expected"),
    [
        (1, "chr1"),
        ("1", "chr1"),
        ("chr1", "chr1"),
        (23, "chrX"),
        ("23", "chrX"),
        ("X", "chrX"),
        ("chrX", "chrX"),
        (24, "chrY"),
        ("MT", "chrM"),
        ("M", "chrM"),
        ("chrM", "chrM"),
        ("chr22", "chr22"),
    ],
)
def test_ucsc_chrom(chrom, expected):
    assert _ucsc_chrom(chrom) == expected
