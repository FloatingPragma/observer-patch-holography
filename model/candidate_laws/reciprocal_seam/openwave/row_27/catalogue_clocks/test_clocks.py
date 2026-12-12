"""Independent local filters and changed-frame sensitivity."""

from fractions import Fraction as Q
import json
from pathlib import Path

import pytest

from model.candidate_laws.reciprocal_seam.openwave.row_27.catalogue_clocks.clock import (
    NEAR,
    FAR,
    align,
    certify_rank,
    stencil,
    timestamps,
    transform,
)


def test_scaled_filters_against_direct_seam_values():
    seq = [(-1) ** k * k**3 + 15 for k in range(31)]
    for p in (NEAR, FAR):
        tap = stencil(p)
        h = len(tap) // 2
        raw = transform(seq, p)
        assert tap == tap[::-1]
        for n, x in enumerate(raw, 4):
            independent = sum(
                c * Q(seq[n + j - h], 9 ** (1 + n + j - h)) for j, c in enumerate(tap)
            )
            assert independent == Q(x, 9 ** (1 + n))


def test_unknown_local_origins():
    # No raw ticks, phase or transfer amplitudes given to the comparator.
    a = timestamps("110100001011", 6, 3, 12)
    b = timestamps("0100001011", 6, 2, 33)
    fit = align(a, b)
    assert fit["missed"] == 0 and fit["rate"] == "2/3" and fit["offset"] == "21"
    with pytest.raises(ValueError, match="Repeated"):
        align(a, timestamps("11111111111", 6))


def test_rank_and_wrong_branch():
    assert certify_rank([1, 2, 3, 4, 5], [1, -2, 1])["order"] == 2
    with pytest.raises(ValueError, match="Singular"):
        certify_rank([0] * 5, [1, -2, 1])
    with pytest.raises(ValueError, match="Recurrence"):
        certify_rank([1, 2, 3, 4, 5], [1, -1, 1])


def test_receipts():
    q = json.loads(Path(__file__).with_name("measurements.json").read_text())
    c = q["clock"]
    r = q["replay"]["shots"]
    assert c["centres"] == 2992 and c["unique_100"] == 2893
    assert c["compare"]["rate"] == "1" and c["compare"]["missed"] == 0
    assert c["jump"]["missed"] == 1201
    assert q["spectrum"]["switching"]["order"] == 100
    assert q["spectrum"]["missed_by_fixed"] == 250
    assert r["0"]["sighting"]["first"] == [2, 3]
    assert r["43"]["sighting"]["first"] == [4, 5]
    assert r["17"]["sighting"] is None
