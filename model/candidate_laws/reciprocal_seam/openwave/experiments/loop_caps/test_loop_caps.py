"""Check the filter, covariance reader and gravitational inference separately."""

from fractions import Fraction as Q
import json
import mpmath as mp
import numpy as np
import pytest
from scipy.sparse import csr_matrix

from model.candidate_laws.reciprocal_seam.openwave.experiments.loop_caps import (
    charge,
    measure,
    pulses,
    receiver,
    release,
)

BOOK = json.loads((pulses.HERE / "readings.json").read_text())


def test_phase_filter_at_endpoints():
    w = pulses.harmonics()
    with mp.workdps(52):
        for lam in (mp.mpf("0.01"), mp.mpf("0.1"), mp.mpf("2.7"), mp.mpf("9")):
            theta = mp.acos(1 - lam / 18)
            value = (
                mp.fsum(x * mp.cos(2 * j * theta) for j, x in enumerate(w)) / pulses.W
            )
            assert abs(value - 1 / mp.sqrt(lam * (1 - lam / 36))) < mp.mpf("1e-25")
        for eigen in (1, charge.UNIT // 3, charge.UNIT - 1):
            s = mp.sqrt(mp.mpf(eigen) / charge.UNIT)
            target = mp.atanh(s) / s
            a, b = charge.integral(eigen)
            assert (
                mp.mpf(a.numerator) / a.denominator
                <= target
                <= mp.mpf(b.numerator) / b.denominator
            )


def test_split_integer_updates():
    rng = np.random.default_rng(260304)
    a = 1 - np.eye(7, dtype=np.int64)
    a[0, 1] = a[1, 0] = 0
    k = a.sum(axis=1)[:, None]
    h = pulses.LIMB
    x = rng.integers(-h, h, (7, 6)), rng.integers(0, h, (7, 6))
    y = x

    def packed(z):
        return z[0].astype(object) * h + z[1]

    for _ in range(3):
        want = (4 * k * packed(x) + 2 * a @ packed(x)) // (3 * k) - packed(y)
        y, x = x, pulses.evolve(csr_matrix(a), x, y, k)
        assert np.array_equal(want, packed(x))


def test_free_oscillator_and_failed_proposal():
    # Two equal modes, condition on total flux and retain their difference.
    g = pulses.GRID
    x = np.array([[0, 0], [0, 2 * g]], dtype=object)
    p = np.eye(2, dtype=object) * g
    w, z, lam = charge.propose(x, p)
    floor, err = charge.certify(x, p, (w, z, lam))
    assert floor == Q(3, 4) and err < Q(1, 10**18)
    with pytest.raises(ValueError):
        charge.certify(x, p, (w, 0 * z, lam))


def test_common_moment_control():
    rows = BOOK["caps"]
    witness = measure.rank_witness(rows)
    assert 0 < Q(witness["upper"]) < 1
    assert Q(witness["rise_lower"]) > Q(356, 1000)
    # Force a synthetic two-moment answer. Its inverse test must fail.
    control = [
        dict(
            bounds={
                k: [r * m - j / r] * 2
                for k, m, j in zip(measure.COLUMNS, (1, 2, 3), (1, 3, 4), strict=True)
            }
        )
        for r in (2, 4, 8)
    ]
    with pytest.raises((ValueError, np.linalg.LinAlgError)):
        measure.rank_witness(control)


def test_receiver_and_holds():
    record = BOOK["receiver"]
    lo, hi = record["interval"]
    assert 0.5 < lo < 0.75 < hi < 1
    with pytest.raises(ValueError):
        receiver.infer([1.0, 1.0], 2, 3)
    assert record["forecast"]["10"]["-3"][0] > 0 > record["forecast"]["12"]["-3"][1]
    for n, row in record["held"].items():
        for q, value in row.items():
            a, b = record["forecast"][n][q]
            assert a <= value <= b
    observed = BOOK["transfers"]
    assert [
        observed["stations"][str(i)]["first_nonzero"] for i in release.STATIONS
    ] == [5, 7, 9]
    assert Q(observed["listener"]["field_square_contrast"]) == Q(8, 3**14)
