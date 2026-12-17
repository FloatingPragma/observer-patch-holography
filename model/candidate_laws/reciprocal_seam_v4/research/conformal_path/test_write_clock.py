"""Check the modular reading with a small physical chart and the five self records."""

import json

import numpy as np
import pytest
from flint import arb, ctx

from . import write_clock as wc
from .merged_chart import board


def test_small_chart_clock():
    with ctx.workprec(150):
        chart = board(1)
        w, u = np.linalg.eigh(chart.matrix.toarray())
        phi = 2 * np.arcsin(np.sqrt(w[1:]) / 6)
        for index in [0, 2, 25]:
            weights = (chart.k[index] @ u[:, 1:]).ravel() ** 2
            m = np.cos(np.outer(np.arange(257), phi)) @ weights
            re, im, k, tail = wc.differences([arb(str(v), "1e-12") for v in m])
            assert k == 127 and tail < 0.003
            exact = np.exp(-1j * np.outer(np.arange(3), phi)) @ (
                12 * weights * np.sin(phi)
            )
            for i, v in enumerate(exact):
                assert re[i].contains(arb(str(v.real)))
                if i:
                    assert im[i - 1].contains(arb(str(-v.imag)))
            v, c, b = exact[0].real, exact[1].real, -exact[1].imag
            interval, ratio = wc.interval(re[0], re[1], im[0])
            theta = np.arccos(c / v)
            r = v * np.sin(theta) / b
            beta = np.log((r + 1) / (r - 1))
            assert ratio.contains(arb(str(r)))
            assert interval.contains(arb(str(theta / beta)))
            assert re[2] > 2 * re[1] ** 2 / re[0] - re[0]
            # Canonical change of variables maps the original pair to one thermal oscillator.
            l = np.sqrt(np.sin(theta) / (2 * b))
            matrix = l * np.array(
                [[1, 0], [-np.cos(theta) / np.sin(theta), 1 / np.sin(theta)]]
            )
            cov = np.array([[v, c + 1j * b], [c - 1j * b, v]])
            np.testing.assert_allclose(
                matrix @ cov @ matrix.T, [[r / 2, 0.5j], [-0.5j, r / 2]], atol=1e-13
            )
            np.testing.assert_allclose(
                np.array([np.cos(theta), np.sin(theta)]) @ matrix, [0, l], atol=1e-13
            )


def test_unsupported_clock():
    with pytest.raises(ValueError):
        wc.interval(arb(1), arb(0), arb(1))
    with pytest.raises(ValueError):
        wc.interval(arb(2), arb(1), arb(0))
    with pytest.raises(ValueError):
        wc.recover([1, 0], "1e-12")


def test_slot_zero_only():
    records = json.loads(
        (wc.HERE / "local_pair_phases.json").read_text(), parse_float=str
    )
    # No mixed data, geometry, second or third slot, or calibration apparatus.
    observed = {k: [[s[0]] for s in records["increments"][k]] for k in "ABCDE"}
    calculated = wc.report(observed)
    stored = json.loads((wc.HERE / "write_clock.json").read_text())
    for k, row in calculated.items():
        assert row["harmonics"] == 767
        assert row["twice_symplectic_eigenvalue"][0] > 1
        assert row["excess_over_fixed"][0] > 0.15
        assert row["sum_two"][1] < row["skipping_one"][0]
        for key, value in row.items():
            np.testing.assert_allclose(value, stored[k][key], atol=1e-7, rtol=0)
    c, d = (calculated[k]["modular_interval"] for k in "CD")
    assert 9.435 < 59 * c[0] < 59 * c[1] < 9.441
    assert 10.066 < 59 * d[0] < 59 * d[1] < 10.071
