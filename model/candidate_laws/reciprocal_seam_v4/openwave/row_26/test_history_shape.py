"""Check observed histories by direct intervening measurements and full entropy."""

import json
from math import log, sqrt

import numpy as np

from . import history_shape as hs


def test_complete_survey():
    record = hs.receipt()
    assert record == json.loads(hs.OUT.read_text())
    scores = record["slopes_FR"]
    assert len(scores) == 31
    assert [k for k, (a, b) in scores.items() if min(a, b) > 0] == ["013"]
    assert sum(a * b < 0 for a, b in scores.values()) == 22
    assert sum(a == b == 0 for a, b in scores.values()) == 8


def test_full_scores_and_support():
    directions = hs.lp.launch_directions()
    for site in (2, 5):
        seen = np.array([word[site - 1] for word in hs.lp.WORDS])
        selectors = [np.outer(seen == k, seen == k) for k in (0, 4)]
        # Propagate subnormalised branches, taking no reading at 2.
        x = np.array([hs.lp.ID / 20, directions["F"], directions["R"]])
        paths = [x]
        for t in range(4):
            if t:
                turn = hs.lp.B if t % 2 else hs.lp.A
                paths = [turn @ p @ turn.conj().T for p in paths]
            if t != 2:
                paths = [p * s for p in paths for s in selectors]
        p, a, b = np.trace(paths, axis1=2, axis2=3).real.T
        np.testing.assert_allclose(
            np.stack((p, a, b), axis=1),
            np.asarray(hs.table(site, (0, 1, 3)), float),
            rtol=0,
            atol=1e-13,
        )
        f, r = -np.array([a, b]) @ np.log(p)
        assert np.isclose(f, (25 * log(8 / 3) - 33 * log(2)) / 8, rtol=0, atol=1e-13)
        assert np.isclose(r, (21 * log(2) - 13 * log(8 / 3)) / 16, rtol=0, atol=1e-13)
        assert abs(r / f - 0.548102071) < 1e-9
        for score, delta in ((f, a), (r, b)):
            plus, minus = p + delta / 4096, p - delta / 4096
            # ΔH=ΔK−ΔD with D the relative entropy against the uniform-launch law.
            change = minus @ np.log(minus) - plus @ np.log(plus)
            correction = plus @ np.log(plus / p) - minus @ np.log(minus / p)
            assert abs(change + correction - score / 2048) < 1e-14


def test_aperture_and_deliberate_lottery():
    record = json.loads(hs.OUT.read_text())
    f, r = np.array(record["slopes_FR"]["013"]) / hs.SCALE
    x = record["fitted_radius"] / hs.SCALE
    assert x * x > 7 / 4
    ratio = record["ratio_013"] / hs.SCALE
    # The three coefficients have separate nearest-billionth rounding.
    assert abs((1 - 0.75 / (x * x - 0.25)) - ratio) < 1e-9
    assert abs(r - f * ratio) < 1e-9
    eps = 2 * sqrt(log(1600) / (2 * 2**38)) * log(8 / 3)
    assert eps < 7.19e-6
    for target in (4 / 5, 11 / 15):
        assert (target * f - r) / 2048 > (1 + target) * eps
    w = record["weight_01"] / hs.SCALE
    a, b = np.array(record["slopes_FR"]["01"]) / hs.SCALE
    assert abs(((1 - w) * r + w * b) / ((1 - w) * f + w * a) - 0.8) < 1e-8


def test_shifted_entropies_and_supplied_tuning():
    d = json.loads(hs.OUT.read_bytes())
    arms = hs.lp.launch_directions()
    # Orthogonal null directions, independently obtained in the Hermitian basis.
    u = np.asarray(hs.lp.matched().transpose().tolist(), float).reshape(4, 2, 20, 20)
    z = u[:, 0] + 1j * u[:, 1]
    z /= np.linalg.norm(z, axis=(1, 2))[:, None, None]
    _, s, v = np.linalg.svd(
        np.array([[np.vdot(e, a).real for a in z] for e in hs.lp.P[1:3]])
    )
    assert s[1] > 1e-4
    changes = np.array([arms["F"], arms["R"], *np.einsum("ij,jkl->ikl", v[2:], z)])

    def scores(site, key):
        effects = hs.lp.histories(site, tuple(map(int, key)))
        p = effects.trace(axis1=1, axis2=2).real / 20
        increments = np.einsum("ijk,akj->ai", effects, changes).real
        return -increments[:, p > 0] @ np.log(p[p > 0])

    shifts = {k: scores(3, k) - scores(2, k) for k in d["shifts_FR"]}
    assert len(shifts) == 31
    assert sum(x * y < -1e-6 for x, y, *_ in shifts.values()) == 21
    assert sum(max(abs(x), abs(y)) < 1e-11 for x, y, *_ in shifts.values()) == 10
    for k, (x, y, a, b) in shifts.items():
        np.testing.assert_allclose(
            [x, y], np.array(d["shifts_FR"][k]) / hs.SCALE, rtol=0, atol=5.1e-10
        )
        if k in d["hidden"]:
            assert abs(a) + abs(b) > 1e-6
        else:
            assert y + 0.336 * x < 1e-12 and abs(a) + abs(b) < 1e-12
    for label, target in (("half", 0.5), ("one", 1)):
        weights = np.array(d["lottery_014_034_124"][label]) / hs.SCALE
        x, y, a, b = weights @ np.array([shifts[key] for key in ("014", "034", "124")])
        assert x > 0.006 and abs(y - target * x) < 5e-9
        assert abs(a) + abs(b) < 5e-9
