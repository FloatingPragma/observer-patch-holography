"""Regressions for confusing a pointer or orbital sign with a rest mass."""

from itertools import product

import numpy as np
import pytest

from .headline import decode
from .instrument import HISTORIES, extract, outcomes, source_checks


@pytest.fixture(scope="module")
def stocks():
    return extract()[2]


def table(data, mode, pointer, hist, k=64):
    return np.asarray(outcomes(mode, pointer, k, hist, data))


@pytest.mark.parametrize("port", [1, 2, 4, 10])
def test_complete_record_invariance_and_converter_sensitivity(stocks, port):
    d = stocks[port]
    for mode in ("pair", "single"):
        for ptr in ("sharp", "mixed"):
            ref = table(d, mode, ptr, "canonical")
            for h in HISTORIES:
                np.testing.assert_allclose(
                    table(d, mode, ptr, h), ref, rtol=0, atol=1e-12
                )
        np.testing.assert_allclose(
            table(d, mode, "erased", "left_rephased_pointer"),
            table(d, mode, "erased", "canonical"),
            rtol=0,
            atol=1e-12,
        )
    for k in (0, 16, 32, 64):
        np.testing.assert_allclose(
            table(d, "pair", "erased", "canonical", k),
            table(d, "pair", "erased", "uniform", k),
            rtol=0,
            atol=1e-12,
        )
    assert (
        np.max(
            abs(
                table(d, "single", "erased", "canonical")
                - table(d, "single", "erased", "uniform")
            )
        )
        > 0.03
    )


def test_only_the_matched_real_blank_introduces_the_apparent_half_turn(stocks):
    for port, data in stocks.items():
        b, _, u1, u0, u, h = data
        nums, moved = source_checks(port, b, u, h)
        assert moved == pytest.approx(0.5) and nums == pytest.approx([0, 1, 0])
        for rot, ray in ((u1, u), (u0, h)):
            inner = float(ray @ np.linalg.matrix_power(rot, 8) @ ray)
            assert inner > 0
        occupied = float(u @ np.linalg.matrix_power(u1, 64) @ u)
        blank = float(h @ np.linalg.matrix_power(u0, 64) @ h)
        assert occupied > 0 and bool(blank < 0) == (port == 1)


def test_all_original_starts_and_opposite_bias_reads():
    out = decode()
    assert out["combined_starts"] == 2172649472
    for lab in out["labs"]:
        for s in lab["sources"]:
            d = s["estimates"]
            for mode, hist in product(("pair", "single"), ("left", "uniform")):
                if (mode, hist) == ("pair", "uniform"):
                    continue
                assert (
                    d[mode + "/" + hist]["interval"][0]
                    > d[mode + "/canonical"]["interval"][1]
                )
            assert d["pair/right"]["interval"][1] < 0
