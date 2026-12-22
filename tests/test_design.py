"""Smoke tests: the contract the R caller depends on.

Not a test of primer3 itself. These check the three things a caller can be broken by:
the row width, that a failed amplicon still produces a row, and that every value is a
string already formatted for writing.
"""

import random

from primer3_panel import COLS, design


def _template(n=1400, seed=1):
    rng = random.Random(seed)
    return ''.join(rng.choice('ACGT') for _ in range(n))


def test_rows_match_cols_width():
    rows = design("amp1", _template(), target_start=690, target_len=12)
    assert rows, "a design call must always return at least one row"
    assert all(len(r) == len(COLS) for r in rows)


def test_every_value_is_a_string():
    rows = design("amp1", _template(), target_start=690, target_len=12)
    assert all(isinstance(v, str) for r in rows for v in r)


def test_impossible_target_still_returns_one_row_with_an_explanation():
    # Long enough for the product range, but every candidate window fails the GC and
    # poly-X guards, so primer3 returns no pair. The caller must still see the amplicon.
    #
    # Note the template IS long enough on purpose: primer3 RAISES OSError when the
    # included region is shorter than PRIMER_PRODUCT_SIZE_RANGE, rather than returning
    # zero pairs, and that error is left to propagate -- it means the caller handed in
    # a template it should not have built, which is worth stopping for.
    rows = design("amp_poly", "A" * 600 + "C" * 20 + "A" * 600,
                  target_start=600, target_len=20)
    assert len(rows) == 1
    assert rows[0][0] == "amp_poly"
    assert rows[0][1] == "0"
    # the three *_EXPLAIN columns are last
    assert any(rows[0][-3:]), "a zero-pair row must carry primer3's explanation"


def test_template_shorter_than_product_range_raises():
    import pytest
    with pytest.raises(OSError):
        design("amp_short", _template(120), target_start=50, target_len=10)


def test_amplicon_id_is_echoed():
    rows = design("WEIRD/ID 1", _template(), target_start=690, target_len=12)
    assert all(r[0] == "WEIRD/ID 1" for r in rows)
