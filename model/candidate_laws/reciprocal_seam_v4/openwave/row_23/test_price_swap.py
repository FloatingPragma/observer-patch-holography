"""Infer both local increments from independent sharp launches and predict the bridge."""

import json

import numpy as np

from . import price_swap as s


DATA = json.loads(s.OUT.read_bytes())


def stay(delta):
    """One unequal B contact relative to paying the original electric wait."""
    w = np.hypot(s.G, delta / 2)
    return np.exp(-1j * (s.G + delta / 2)) * (
        np.cos(w) + 1j * delta * np.sin(w) / (2 * w)
    )


def prediction(left, right, touch):
    # Any hop at B leaves the selected local populations. A real column with
    # first component positive fixes each receiver's local phase convention.
    def frame(step):
        _, u = np.linalg.eigh([[0, -s.G], [-s.G, step]])
        return u * np.sign(u[0])

    basis = np.kron(frame(left), frame(right))
    amp = np.array(
        [
            np.exp(-1j * (i * left + j * right))
            * (1 if i else stay(-left))
            * (stay(right) if j else 1)
            * (stay(left if i else -right) if touch and i == j else 1)
            for i in range(2)
            for j in range(2)
        ]
    )
    return basis.T @ (basis[:, 2] * amp)


def test_predictions_from_single_cell_comparisons():
    pilots = json.loads(s.p.OUT.read_bytes())
    assert DATA["manifest_sha256"] == pilots["manifest_sha256"]
    assert DATA["holders"] == pilots["holders"]
    for row, case in zip(DATA["trials"], pilots["cases"], strict=True):
        b = case["bias"]
        assert b == row["bias"]
        steps = [s.p.c.increments(sharp, s.G)[0] for sharp in case["sharp"]]
        np.testing.assert_allclose(steps, np.array([3, -3]) / 36 + b / 18, atol=1e-12)
        for live, rec in [(True, "count2"), (False, "no_bridge")]:
            a = prediction(*steps, live)
            np.testing.assert_allclose(
                abs(a) ** 2, row[rec]["rates"], atol=1e-11, rtol=0
            )
            np.testing.assert_allclose(
                a[[1, 0]] * a[[2, 3]].conj(), s.read(row[rec]), atol=1e-11, rtol=0
            )
        left, right = map(s.gap, steps)
        np.testing.assert_allclose(
            s.read(row["count2"]) * np.exp(1j * np.array([left - right, left + right])),
            s.read(row["count3"]),
            atol=1e-11,
            rtol=0,
        )


def test_supplier_and_no_exchange_controls():
    fresh = s.report()
    for key in ("manifest_sha256", "rates", "signs", "start"):
        assert fresh[key] == DATA[key]
    assert list(fresh["holders"]) == DATA["holders"]
    for a, b in zip(fresh["trials"], DATA["trials"], strict=True):
        for key, value in b.items():
            if isinstance(value, dict):
                for part, nums in value.items():
                    np.testing.assert_allclose(nums, a[key][part], atol=1e-10, rtol=0)
            else:
                np.testing.assert_allclose(value, a[key], atol=1e-10, rtol=0)
        assert 0.076 < a["count2"]["rates"][1] < 0.077
        assert a["witness"] > 0.105
        assert a["mean_work"] < -0.17
        assert a["sd_min_at_error_001"] > 0.57
        assert a["folded_sd_min"] > 0.579
        assert abs(s.read(a["count3"]) - s.read(a["count2"])).sum() > 0.137
        omitted = a["no_bridge"]
        ll, lh, _, hh = omitted["rates"]
        assert lh > 0.011
        assert abs(s.read(omitted)[0]) ** 2 <= ll * hh + 1e-12
        np.testing.assert_allclose(
            a["count2"]["rates"], a["sharp"]["rates"], atol=1e-11
        )
        keep = s.read(a["count2"])[0] if not b["bias"] else 0
        np.testing.assert_allclose(s.read(a["sharp"]), [keep, 0], rtol=0, atol=1e-11)
    equal, detuned = fresh["trials"]
    assert abs(equal["reversal_work"]) < 1e-12
    assert -0.00589 < detuned["reversal_work"] < -0.00588
    assert abs(s.read(detuned["count3"])[0] - s.read(detuned["count2"])[0]) > 0.00076


def test_price_eigenvectors_and_minimum_spread():
    links = s.p.c.waves.wiring(False)
    for row in DATA["trials"]:
        src, v, steps = s.prepare(links, row["bias"])
        h = src._generator(src.layers[0])
        costs = np.diag(v.T @ h @ v)
        left, right = map(s.gap, steps)
        np.testing.assert_allclose(h @ v, v * costs, atol=1e-12, rtol=0)
        np.testing.assert_allclose(
            costs - costs[0], [0, right, left, right + left], atol=1e-12
        )
        state = src.evolve(2, v[:, 2])
        residual = h @ state - state * np.vdot(state, h @ state)
        assert np.linalg.norm(residual) >= row["supplier_sd_min"]
        # Weighted sum of the two disjoint two-line variances.
        var = 0
        for i, j in [(0, 3), (1, 2)]:
            part = v[:, [i, j]]
            ray = part @ (part.T @ state)
            mean = np.vdot(ray, h @ ray) / np.vdot(ray, ray)
            var += np.linalg.norm(h @ ray - mean * ray) ** 2
        assert abs(var - row["supplier_sd_min"] ** 2) < 1e-11
