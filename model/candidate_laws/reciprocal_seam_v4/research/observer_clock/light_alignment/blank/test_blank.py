"""Check the blank, the signed ambiguity and the bound on unmeasured modes."""

from fractions import Fraction

import numpy as np
import pytest
from scipy.linalg import expm
from scipy.sparse import diags

from . import reader, spectrum


def test_blank_instrument_and_shift_controls():
    result = reader.experiment()
    modes = result["modes"]
    assert modes["lower"] == .0228
    assert .02725247 < modes["trial"] < .02725249
    assert 0 < modes["tail"] < 4e-12
    assert 0 < modes["factor_error"] < 1e-5
    assert [(r["park"], r["neighbour"]) for r in result["records"]] == [(12, 1), (18, 1057)]
    for row, base in zip(result["records"], [.948017, 1.037340], strict=True):
        assert abs(row["base"]-base) < 1e-6
        assert row["controller_sites"] == 5111 and 0 <= row["spread"] < 3e-12
        full = row["full"]
        assert full == row["redistributed"]
        assert full["low_refusal"] and not full["high_refusal"]
        assert full["high_hit_floor"] > .143 and full["high_miss_ceiling"] < 1.2e-13
        assert row["gradient_low_hit_floor"] > .052
        assert full["leaf_excess_ceiling"] < 1.38e-10
        low, high = row["nonnegative_holding_interval"]
        assert .022799999 < low < high < .027253
        assert row["added"]["high_refusal"] and row["added"]["high_hit_floor"] == 0
        # A held reference gives identical differences in both laws.
        for key in ("lower", "trial_ceiling"):
            assert row["added"][key]-full[key] == pytest.approx(2/108)


def test_one_link_has_a_separate_electric_calibration():
    for offset in range(5):
        lo, hi = reader.leaf(offset)
        assert lo < Fraction(offset, 108) < hi
        assert hi-lo == 2*reader.BIN
    assert reader.decode_leaf(10, reader.purchases.FINE) == reader.leaf(0)
    with pytest.raises(ValueError):
        reader.decode_leaf(1, -1)
    with pytest.raises(ValueError):
        reader.leaf(8)
    with pytest.raises(ValueError):
        reader.remove_park(.02, .03, -1., 0.)


def test_excited_star_against_explicit_number_states():
    # An asymmetric three-port star. One link uses the reverse orientation.
    # Integrate out every positive occupation in a finite independent replay.
    edges = np.array([[0, 1], [2, 0], [0, 3]])
    alpha = np.array([[.23], [.12], [-.19]])
    theta = .34
    n, size = 4, 18
    g, cut = spectrum.bath.G, spectrum.CUT
    block, penalty, tail = spectrum.reduction(np.array([theta]), alpha, edges, n)
    destroy = np.diag(np.sqrt(np.arange(1, size)), k=1)
    number = np.arange(size)*theta
    h = np.kron(np.eye(n), np.diag(number))
    for (i, j), (shift,) in zip(edges, alpha, strict=True):
        start, stop = np.eye(n)[[i, j]]
        write = expm(shift*(destroy.T-destroy))
        move = np.kron(stop[:, None], np.eye(size))-np.kron(start[:, None], write.T)
        h += g*move @ move.T
    zero = np.arange(n)*size
    pos = np.delete(np.arange(n*size), zero)
    off = h[np.ix_(zero, pos)]
    exact = off @ np.linalg.solve(h[np.ix_(pos, pos)]-cut*np.eye(len(pos)), off.T)
    loose = (off/(np.tile(number, n)[pos]-cut)) @ off.T
    np.testing.assert_allclose(block.toarray(), h[np.ix_(zero, zero)], atol=1e-13, rtol=0)
    assert np.linalg.eigvalsh(loose-exact).min() > -1e-13
    # In a single mode the harmonic-mean inequality is sharp before
    # replacing cut/m by cut/2. Test the actual signed cross terms.
    assert np.linalg.eigvalsh(penalty.toarray()-loose).min() >= -tail-1e-13
    assert abs(penalty.toarray()[1, 2]) > .01
    with pytest.raises(ValueError):
        spectrum.reduction(np.array([cut]), alpha, edges, n)


def test_square_witness_rejects_negative_direction():
    with pytest.raises(ValueError):
        spectrum.factor_error(diags([1., -.01, 2.]))
    assert spectrum.factor_error(diags([1., .01, 2.])) < 1e-6
