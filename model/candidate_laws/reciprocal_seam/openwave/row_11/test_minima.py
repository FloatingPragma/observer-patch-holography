"""Check the reported pulse signs, label transfer and calibration without a spectrum."""

import json
from fractions import Fraction as F

import pytest

from model.candidate_laws.reciprocal_seam.openwave.row_11 import minima as m


def test_registered_columns():
    data = json.loads((m.HERE / "columns.json").read_bytes())
    result = json.loads((m.HERE / "readings.json").read_bytes())
    bank = data["balanced"]
    field, outside, odd, launches = m.read_bank(bank)
    assert outside == 442
    modes, _ = m.flag_bank(odd, launches)
    assert (
        m.sector_audit(field, odd, modes) == result["banks"]["balanced"]["sector_audit"]
    )
    # Direct difference of squared amplitudes on the two outcomes of each exchange.
    for trial, u in zip(result["probes"], modes, strict=True):
        for p in m.PAIRS:
            swapped = m.IDENTITY - 2 * odd[p]
            w = (m.IDENTITY - 2 * odd[trial["pair"]]) * u
            expected = sum((a - b) ** 2 for a, b in zip(u, swapped * u)) / (
                4 * u.dot(u)
            )
            after = sum((a - b) ** 2 for a, b in zip(w, swapped * w)) / (4 * w.dot(w))
            assert str(expected) == trial["initial"]["odd"][p]
            assert str((expected + after) / 2) == trial["quarter"]["odd"][p]
        assert sum(map(F, trial["quarter_tag_probabilities"])) == 1
    bank["swaps"]["12"][0] = "01"
    with pytest.raises(ValueError):
        m.read_bank(bank)


def test_gap_and_tag_robustness():
    half = m.s.Rational(1, 2)
    assert m.gap_test([half, 2 * half, 3 * half])["within_rounding"] is False
    assert m.gap_test([half, 207 * half, 3477 * half])["within_rounding"] is True
    result = json.loads((m.HERE / "readings.json").read_bytes())
    assert result["banks"]["tree"]["sector_audit"]["stationary_ceiling"] == 0
    for triple in result["banks"]["balanced"]["triples"]:
        tags = sorted(triple["tags"], key=lambda tag: F(tag["work"]))
        for j, tag in enumerate(tags):
            changes = {p: F(v[0]) for p, v in tag["full_swap_odd_even"].items()}
            assert (
                min(changes["01"], changes["34"])
                == max(changes["01"], changes["34"])
                == 0
            )
            assert (min(changes[p] for p in m.LOCAL) < 0) == (j > 0)
            assert (min(changes[p] for p in triple["enabled"]) < 0) == (j == 2)
