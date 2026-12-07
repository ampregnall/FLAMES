from __future__ import annotations

import logging

import pandas as pd
from pyliftover import LiftOver

log = logging.getLogger(__name__)

_CHROM_ALIASES = {"23": "X", "24": "Y", "MT": "M"}


def _ucsc_chrom(chrom: str | int) -> str:
    """Normalise 1 / '1' / 'chr1' / 23 -> 'chr1' / 'chrX' (UCSC style)."""
    c = str(chrom).removeprefix("chr")
    return f"chr{_CHROM_ALIASES.get(c, c)}"


def liftover_row(chrom: str | int, pos: int, lo: LiftOver) -> int | None:
    """Lift a single 1-based position. Returns the new 1-based position, or None."""
    src = _ucsc_chrom(chrom)
    hits = lo.convert_coordinate(src, int(pos) - 1)  # pyliftover is 0-based

    # None -> chromosome not in chain file; [] -> position unmapped
    if not hits:
        log.debug("Unmapped: %s:%s", src, pos)
        return None
    if len(hits) > 1:
        log.debug("Ambiguous (%d hits): %s:%s", len(hits), src, pos)
        return None

    new_chrom, new_pos0, strand, _score = hits[0]
    if new_chrom != src:
        log.debug(
            "Chromosome changed: %s:%s -> %s:%s", src, pos, new_chrom, new_pos0 + 1
        )
        return None
    if strand == "-":
        log.debug(
            "Reverse-strand mapping: %s:%s (alleles would need complementing)", src, pos
        )

    return new_pos0 + 1


def liftover_df(
    df: pd.DataFrame,
    lo: LiftOver,
    chrom_col: str,
    pos_col: str,
    out_col: str,
) -> pd.DataFrame | None:
    """Add `out_col` with lifted positions; drop variants that fail liftover."""
    out = df.copy()
    out[out_col] = pd.array(
        [liftover_row(c, p, lo) for c, p in zip(out[chrom_col], out[pos_col])],
        dtype="Int64",
    )

    n_fail = int(out[out_col].isna().sum())
    if n_fail:
        log.warning("%d/%d variants failed liftover and were dropped", n_fail, len(out))

    out = out.dropna(subset=[out_col]).reset_index(drop=True)
    if out.empty:
        log.warning("No variants could be lifted over")
        return None
    # NAs are gone; use plain int64 so downstream numpy reshaping/broadcasting works
    out[out_col] = out[out_col].astype("int64")
    return out
