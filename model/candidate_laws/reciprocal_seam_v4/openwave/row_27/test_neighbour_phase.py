"""Use joint upper and colour positions, including the parked arm, to check the detector."""

import json
from math import asin, sqrt

import numpy as np
from scipy.linalg import expm

from . import neighbour_phase as m

RAW = json.loads(m.OUT.read_bytes())
U = RAW["unit"]


def joint(high, chi=1 / 108, donor=True, durations=(1, 1, 1)):
    # The colour never leaves the four live sites. The upper can also be parked.
    basis = [
        (c, u)
        for c in (917, 919, 925, 950)
        for u in (917, 919, 925, 950, 951)
        if c != u
    ]
    # The donor link has outward flux -1 except with the colour at the donor.
    # Add one more square with the colour at either outer live seat.
    field = [int(c != 919) + int(c in (925, 950)) for c, _ in basis]
    visits = []
    for a, b in [(925, 917), (950, 917), (917, 919)]:
        swap = {a: b, b: a}
        indices = [basis.index((swap.get(c, c), swap.get(u, u))) for c, u in basis]
        eye = np.eye(len(basis))
        rate = np.pi / 4 if donor or 919 not in (a, b) else 0
        h = np.diag(field) * chi + rate * (eye - eye[indices])
        visits.append(expm(-1j * durations[len(visits)] * h))
    x = np.zeros((len(basis), 6), complex)
    c = 917 if high else 919
    x[basis.index((c, 925))] = [1, 0, *([1 / sqrt(2)] * 4)]
    x[basis.index((c, 951))] = [0, 1, *(np.array([1, -1, 1j, -1j]) / sqrt(2))]
    results = []
    for n in range(9):
        if n in (0, 1, 2, 5, 8):
            rows = []
            for c in (917, 919, 925):
                a = x[basis.index((c, 950))]
                b = x[basis.index((c, 951))]
                rows.append(
                    [abs(a[0]) ** 2, abs(b[1]) ** 2, *(abs(a[2:] + b[2:]) ** 2 / 2)]
                )
            results.append(rows)
        x = visits[n % 3] @ x
    return np.array(results)


def test_every_outcome():
    assert m.run() == RAW
    for high, name in enumerate(("low", "high")):
        np.testing.assert_allclose(
            joint(high), np.array(RAW[name]) / U, atol=1e-12, rtol=0
        )


def contrast(v):
    return v[..., 2] - v[..., 3] + 1j * (v[..., 4] - v[..., 5])


def test_angular_cost_at_launch():
    for emitted, extra in ((True, 0), (False, np.pi / 4)):
        costs = []
        for high in (False, True):
            guide = m.arm(high, emitted)
            costs.append(guide.work(guide.launch(), (0,))["total"] / 6)
        assert abs(costs[1] - costs[0] - 1 / 108 - extra) < 1e-12


def test_first_arrival():
    cal = json.loads(m.Path(m.src.__file__).with_suffix(".json").read_bytes())
    assert cal["first_neutral"]["low"][1][0] * 2 == cal["unit"]
    p = cal["each"]["low"][1][0] / cal["unit"]
    for name, target in [
        ("low", (0.25, 1, 0.5j, 0)),
        ("high", (p / 2, 1 - p + p**2, p * (1 + 1j) / 2, p * (1 - p) ** 2 / 2)),
    ]:
        v = np.array(RAW[name]) / U
        assert not v[:2, :, 0].any() and not contrast(v[:2]).any()
        a, b = v[2].sum(0)[:2]
        z = contrast(v[2]).sum()
        np.testing.assert_allclose(
            [a, b, z, a * b - abs(z) ** 2], target, atol=4e-12, rtol=0
        )
    assert p * (1 - p) ** 2 / 2 > 0.0625
    # A pure change in the time spent at either empty contact gives zero determinant.
    for durations in ((0.4, 0.6, 1), (0.25, 1.3, 1)):
        entries = joint(False, durations=durations)[2]
        t = np.prod([0.5 * (1 - np.exp(-1j * np.pi * w / 2)) for w in durations[:2]])
        a, b = entries.sum(0)[:2]
        z = contrast(entries).sum()
        assert abs(z - t) < 1e-12 and abs(a * b - abs(z) ** 2) < 1e-12


def witness(low, high):
    z = contrast(high) * contrast(low).conj()
    return (z[1] * z[0].conjugate()).imag


def test_donor_and_phase_control():
    lo, hi = (np.array(RAW[k]) / U for k in ("low", "high"))
    z = contrast(hi[3]) * contrast(lo[3]).conj()
    assert z[0].imag < -0.01941 and z[1].imag > 0.02343
    assert max(abs(z[:2])) < 0.03
    assert witness(lo[3], hi[3]) > 0.0005752
    a, b = (joint(high, donor=False)[3] for high in (False, True))
    assert witness(a, b) == 0
    # Changing the law by suppressing the electric term leaves a material contrast.
    assert witness(joint(False, chi=0)[3], joint(True, chi=0)[3]) > 0.00057
    x, y = (contrast(data[2:]).sum(1) for data in (lo, hi))
    assert min(abs(np.r_[x, y])) > 0.35
    np.testing.assert_allclose(
        np.angle(y * x.conj()), [-0.785398, -0.210305, 0.746630], atol=1e-6, rtol=0
    )


def test_joint_rate_budget():
    e = 1e-5
    assert 2 * sqrt(2) * e < 3 * e
    assert 2 * 3 * e + (3 * e) ** 2 < 6.1e-5
    assert 2 * 0.03 * 6.1e-5 + (6.1e-5) ** 2 < 4e-6
    assert 2 * 3 * e + (3 * e) ** 2 + 2 * 9 * e + (9 * e) ** 2 < 0.000241
    assert (0.0625 - 0.000241) / 0.750031 > 0.083
    assert 2 * asin(9 * e / 0.35) < 0.00052
