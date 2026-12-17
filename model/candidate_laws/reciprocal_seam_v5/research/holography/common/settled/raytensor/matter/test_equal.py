"""Check equal gain and its correlated-coin control against held measurements."""

import json
from fractions import Fraction as F

import numpy as np

from . import equal as e


def inside(value, error_pair):
    a, b = error_pair
    return abs(value - a) <= b


def overlap(left, right):
    return abs(left[0] - right[0]) <= left[1] + right[1]


def test_native_replay():
    d = e.run()
    e.experiment.replay(d, json.loads((e.HERE / "equal.json").read_text()))
    for name, bank in d["banks"].items():
        sharp = name != "independent"
        shared = name == "shared_coin"
        assert overlap(bank["forecast_raw"], bank["withheld_raw"]) != shared
        assert overlap(bank["forecast"], bank["withheld"]) != shared
        for j, f in enumerate(bank["frames"]):
            t, x, y, z = map(F, f["normal"])
            assert t * t - x * x - y * y - z * z == 1
            k = F(f["keep"])
            assert F(f["native_gain"]) * k == e.D
            energy = t + (3 * x + 4 * y) / 5 if sharp else t
            coeff = 1 / k if shared else 1
            target = coeff * (energy**2 - int(not sharp))
            assert inside(float(energy * e.D), f["one"])
            assert inside(float(target), f["signed"])
            assert inside(float(energy**2 * coeff), f["unsigned"])
            assert overlap(f["signed"], f["unsigned"]) == sharp
            if name == "sharp":
                assert overlap(f["signed"], d["old_sharp_unsigned"][j])
            if shared:
                assert overlap(f["one"], d["banks"]["sharp"]["frames"][j]["one"])
            joint = np.array(f["joint"])
            assert joint.sum() == sum(f["unsigned_status"]) == e.N
            assert joint.min() >= 0 and joint.shape == (6, 6, 7)
            # Two scores both zero never cause a plus/minus disagreement.
            assert joint[:5, :5][:, :, [0, 1, 3, 4]].sum() == 0
            if shared:
                assert not joint[4].any() and not joint[:, 4].any()
            counts = joint.sum((0, 1))
            raw = (counts[0] - counts[1] + counts[3] - counts[4]) / e.N
            assert raw == f["raw"][0]
            assert abs(f["signed"][0] - 108 * raw / float(e.D**2)) < 1e-13
        if not shared:
            u = np.array([1, 0.6, 0.8, 0])
            truth = np.outer(u, u) if sharp else np.diag([0, 1, 1, 1])
            assert np.all(
                abs(truth[np.triu_indices(4)] - bank["components"]) < bank["widths"]
            )


def test_full_response_law():
    """Rational identity at the actual 57 settings and after the receiver gate."""
    stations, _, m = e.panel.design()
    masses = [a / n for a, n in zip(m, (1, 24, 24, 8), strict=True) for _ in range(n)]
    v = np.array([[F(float(t)) for t in row] for row in stations], dtype=object)
    # A general quadratic in y follows by the constant, linear and quadratic coefficients.
    for f in e.panel.settings():
        p, vals = e.panel.observe(f, False)
        p = F(float(p))
        b = np.array([F(float(x)) / f.gain for x in vals], dtype=object)
        h = (v @ b) ** 2
        mean = masses @ h
        assert 6 * mean == b @ b
        for bad in [False, True]:
            k = e.D / f.gain
            pair = e.statuses(p, k, bad)[5]
            conditional = mean * f.gain**2 / (9 * p**2)
            law = e.paired(1, 1, conditional)
            assert pair * (law[0] - law[1] + law[3] - law[4]) == e.D**2 * (
                b @ b
            ) / 108 / (k if bad else 1)
        a = (mean - h) * masses
        assert sum(a) == 0 and all(a @ v == 0)
        q = (v.T * a) @ v
        trace = np.trace(q)
        assert -2 * trace / 7 == mean / 28
        assert np.all(
            (3 * q + trace * np.eye(3, dtype=int)) * F(2, 7) == -np.outer(b, b) / 28
        )


def test_exact_holdout():
    # Directly check the six-term contrast on a basis for arbitrary symmetric forms.
    a = np.array(
        [F(z, 2205) for z in (-710, 3008, -448, 1280, 1280, 0, 0, -2205, 0, 0)]
    )
    f = e.panel.settings()
    v = np.array([frame.normal for frame in f], dtype=object)
    for i in range(4):
        for j in range(i, 4):
            q = v[:, i] * v[:, j]
            assert a @ q[:10] == q[10]
    expected = (v @ np.array([1, F(3, 5), F(4, 5), 0])) ** 2
    assert expected[10] == F(1681, 1225)
    wrong = expected * np.array([frame.gain / e.D for frame in f])
    assert a @ wrong[:10] - wrong[10] == F(26504, 77175)
