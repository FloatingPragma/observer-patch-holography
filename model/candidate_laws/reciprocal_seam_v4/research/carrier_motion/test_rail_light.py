"""Independent face evolution and boundary checks on the branch contacts."""

from fractions import Fraction
from itertools import product

import numpy as np
from scipy.sparse import csr_matrix

from . import rail_light as r


def test_measured_ruler():
    record = r.light.read("rail_motion")
    data = r.light.read("rail_light")
    assert record["guide"] == data["guide"]

    def ranges(points):
        x = np.array(points)
        return np.linalg.norm(x[:, None] - x[None, :], axis=2)

    for row in record["panels"].values():
        np.testing.assert_allclose(
            ranges(row["positions"]),
            ranges(data["material_position"]),
            atol=2e-13,
            rtol=0,
        )


def test_replay():
    assert r.make() == r.light.read("rail_light")


def test_direct_held_charge_evolution():
    rail, K, A, _, modes, slots = r.window()
    C = csr_matrix(K)
    # Full X-rooted static preparations with the same compensating exterior.
    electric = np.zeros((len(K), 11))
    for slot, (i, j, *_) in zip(slots, rail["edges"], strict=True):
        electric[:, j] = electric[:, i] - modes[slot]
    field = np.zeros((len(A), 11))
    record = r.light.read("rail_light")["pulse"]
    for stop in range(2):
        old = electric
        field = field - C.T @ electric / 3
        electric = electric + C @ (field / A[:, None]) / 3
        for key, q in record.items():
            a, b = map(r.NAMES.index, key)
            c = r.PARENTS[a - 7]
            receiver = modes[slots[b - 1]]
            y = receiver @ (electric - old)
            mean = float(Fraction(q["increment"][stop]))
            assert abs(y[a] - y[c] - mean) < 1e-14
            short = receiver @ (np.round(electric, 6) - np.round(old, 6))
            assert abs(short[a] - short[c] - mean) <= 2.01e-6


def test_magnetic_slots():
    _, K, A, _, U, _ = r.window()
    C = csr_matrix(K)
    e = np.zeros((len(K), len(U)))
    f = C.T @ U.T
    n = np.zeros((11, 11), int)
    for stop in (1, 2, 3):
        f = f - C.T @ e / 3
        e = e + C @ (f / A[:, None]) / 3
        active = np.abs(U @ e).reshape(11, 3, 11, 3).max(axis=(1, 3)) > 1e-10
        n[(n == 0) & active] = stop
    np.testing.assert_array_equal(n, r.light.read("rail_light")["any_first"])


def test_aperture_and_sharp_margin():
    z = r.light.read("rail_light")
    p = np.array(z["material_position"])
    for offsets in product((0, 0.25, 0.5, 0.75, 1), repeat=4):
        a, b, d, e = [
            p[j] + u * (p[7 + i] - p[j])
            for i, (j, u) in enumerate(zip(r.PARENTS, offsets, strict=True))
        ]
        length = np.linalg.norm
        assert (length(a - e) + length(d - b) - length(a - b) - length(d - e)) / 4 >= z[
            "timing"
        ]["range_error_infimum"] - 1e-13
    value = np.array(z["timing"]["corrected_dates"])
    np.testing.assert_array_equal(np.ceil(value), [1, 1, 2, 2])
    # Any proper subset admits additive offsets with positive values.
    bins = np.array([1, 1, 2, 2])
    R = np.array([[1, 0, 1, 0], [0, 1, 0, 1], [1, 0, 0, 1], [0, 1, 1, 0]], float)
    for j in range(4):
        keep = np.arange(4) != j
        base = 0.001 * np.array(z["timing"]["material"])[keep]
        target = 0.99 + 0.02 * (bins[keep] - 1)
        lag = np.linalg.lstsq(R[keep], target - base, rcond=None)[0]
        assert lag.min() > 0
        np.testing.assert_array_equal(np.ceil(base + R[keep] @ lag), bins[keep])
