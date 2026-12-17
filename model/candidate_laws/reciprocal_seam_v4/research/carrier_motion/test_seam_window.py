"""Controls for compact electric tests, inverse calibration and trajectory agreement."""

from copy import deepcopy
from math import factorial

import numpy as np
import pytest

from . import seam_audit as audit
from . import seam_paths as paths
from . import seam_pulses as trial
from . import seam_window as window
from . import seam_words as words
from .test_motion import saved


def test_replay():
    for mod in [window, words, trial, paths, audit]:
        assert mod.make() == saved(mod.__name__.split(".")[-1])


def test_actual_seam_sum():
    # Evaluate the electric Laplacian directly on unit planar modes
    # and compare the chronological weights with the compact telescope.
    f = trial.filters()
    x = np.arange(-trial.N, trial.N + 1)
    weights = -np.cumsum(np.cumsum(f[:0:-1], axis=0), axis=0)[::-1]
    r = np.pad(np.vstack([weights[:0:-1], weights]), ((1, 1), (0, 0)))
    assert np.allclose(
        f[abs(x)], 2 * r - np.roll(r, 1, 0) - np.roll(r, -1, 0), atol=1e-9
    )
    for a, b in [(0.0, 0.0), (0.001, -0.01), (0.02, 0.005), (0.2, -0.3), (2.0, -2.0)]:
        m = 6 - 2 * (np.cos(a) + np.cos(b) + np.cos(a - b))
        angle = 2 * np.arcsin(np.sqrt(m) / 6)
        phases = np.exp(1j * x * angle)
        assert abs((m / 9) * (phases @ r) - phases @ f[abs(x)]).max() < 1e-8
        if a == b:
            assert abs(phases @ f[abs(x)]).max() < 1e-12


def test_disjoint_stars_and_error_cost():
    for short in [True, False]:
        banks = []
        for name in ["L", "R"]:
            points = []
            for n in window.rings(name, short)[1]:
                points += trial.orbit((n, 0 if name == "L" else n))
            contacts = [
                (i + u, j + v)
                for i, j in points
                for u, v in [(0, 0), *trial.orbit((1, 0))]
            ]
            assert len(set(contacts)) == 126
            banks.append(set(contacts))
        assert banks[0].isdisjoint(banks[1])
    for home in saved("seam_window")["homes"].values():
        assert home["total_billionths"] < 73_000_000
        assert home["sum_moduli_ceiling"] == 51


def test_direct_25_strength_sum():
    # Use the actual finite sum of coshes, independent of the
    # moment series used to avoid cancellation in the generator.
    t = np.asarray(words.STRENGTHS, float)
    dy = np.asarray([words.coefficients(j) for j in (1, 2)], float)
    z = np.array([0.89 + 0.13j, 0.03 - 0.948j, -0.012 + 0.4j, 0.72j])
    for w in [0, 0.5j, -0.5j, 0.5 - 0.5j]:
        c = 1 / np.sqrt(1 + 2 * abs(w) ** 2)
        a = c * (-np.sqrt(2) * dy[0] + w * np.sqrt(48) * dy[1])
        assert np.dot(abs(a), np.exp(t * t / 2)) < words.GAIN
        y = np.array([np.cosh(np.outer(z * s, t)) @ a for s in (np.sqrt(2), 2.0)])
        assert np.max(abs(y - words.GAIN * words.source_means(z, w))) < 2e-10
    for j in [1, 2]:
        for k in range(13):
            assert words.moment(words.coefficients(j), k) == int(j == k)
        _, tail, err = words.budget(j)
        assert tail < 1.2e-8 and err < 8e-14
    assert abs(np.sqrt(factorial(4) * 2) - np.sqrt(48)) < 1e-12


def test_inverse_keeps_fourth_sign():
    # Two independent phases of the same launch. Remove either the
    # imaginary interference or the real part and a sign can be missed.
    f = np.array([0.2 + 0.1j, 0.15 - 0.05j])
    for w in [0.25, 0.25j, 0.25 - 0.5j]:
        a, b = paths.decode(words.GAIN * words.source_means(f, w))
        ax, bx = paths.decode(words.GAIN * words.source_means(f, -w))
        assert max(abs(a - ax)) < 1e-11 and max(abs(b + bx)) < 1e-11
        assert min(abs(b - bx)) > 1e-4


def test_normal_moments():
    # Spherical integration of all four derivative components
    # with the angular interference term kept. Check the launch
    # centre and the displacement rate separately.
    u, wu = np.polynomial.legendre.leggauss(12)
    k, wk = np.polynomial.laguerre.laggauss(15)
    for w in [0, 0.25, 0.5j, -0.5j, -0.25 + 0.5j, 0.5 - 0.5j]:
        z = 1 - 1j * w * k[:, None] * u / 2
        wt = (wk * k**2)[:, None] * wu
        norm = np.sum(wt * abs(z) ** 2)
        mean = np.sum(wt * np.real(w * z.conj())) / norm
        speed = np.sum(wt * abs(z) ** 2 * u) / norm
        assert abs(mean + 1j * speed - w / (1 + abs(w) ** 2)) < 2e-13


def test_hold_out_future_and_wrong_phase():
    raw = saved("seam_pulses")
    good = raw["homes"]["L"]
    d = raw["digits"]
    result, p, v, w, _, _ = paths.report(good, d, "L")
    wrong = deepcopy(good)
    # Change only one later answer on an unused detector.
    wrong["cases"][0][-1][2][1][2][0] += 20_000_000
    test, pp, vv, ww, _, _ = paths.report(wrong, d, "L")
    assert np.array_equal(p, pp) and np.array_equal(v, vv) and np.array_equal(w, ww)
    assert test["spare_fourth_max"] > result["spare_fourth_max"]
    wrong = deepcopy(good)
    wrong["cases"][1][7][0][0][1][1] += 1_000_000
    with pytest.raises(ValueError, match="fourth phases"):
        paths.report(wrong, d, "L")


def test_clock_beacons_and_order():
    raw = saved("seam_pulses")
    good = raw["homes"]["R"]
    for key, match in [
        ("clock", "clock"),
        ("blank", "vacuum"),
        ("ranges", "events"),
        ("orientation", "pilot"),
    ]:
        x = deepcopy(good)
        if key == "clock":
            x["clock"][0][1] *= -1
        if key == "blank":
            x["blank"][1][0][1] //= 2
        if key == "ranges":
            x["ranges"][0][1][0] -= 2000000
        if key == "orientation":
            x["orientation"] = [[0, 0], [0, 0]]
        with pytest.raises(ValueError, match=match):
            paths.pilot(x, raw["digits"])


def test_score_and_common_mode_error():
    score = saved("seam_paths")
    assert score["ranges"] == 11100
    assert score["centre_gap"] < 0.00035 and score["distance_gap"] < 4e-6
    for d in score["homes"].values():
        assert d["spare_complex"] == 42300 and d["later"] == 225
        assert d["uncorrected_max"] > 0.36 and d["later_max"] < 0.059
        assert 0.016 < d["clock_drift"] < 0.017 and d["reversed_above_tenth"] == 72
    for d in saved("seam_audit")["comparison"].values():
        assert d["minimum_wrong_side_miss"] > 0.249
        assert min(d["centred_singular_values"]) > 0.80
        assert 0.016 < d["maximum_centre_error"] < 0.017


def test_distance_only_and_plane_control():
    from scipy.spatial.distance import pdist, squareform

    from . import seam_rank as r

    assert r.make() == saved("seam_rank")
    for lab in saved("seam_paths")["estimates"].values():
        for i, x in enumerate(np.asarray(lab["positions"]).transpose(1, 0, 2)):
            d = squareform(pdist(x))
            h = np.eye(75) - np.ones_like(d) / 75
            eig = np.linalg.eigvalsh(-0.5 * h @ (d * d) @ h)
            assert eig[-3] > 0.654 and abs(eig[-4]) < 1e-12
            tol = r.LIMITS[i] * 1e-3
            assert tol * np.linalg.norm(d) + 37.5 * tol**2 < eig[-3]
            # Removing the signed coordinate must destroy the rank certificate.
            assert np.max(abs(x[:, 2])) > 0.39
            plane = x.copy()
            plane[:, 2] = 0
            with pytest.raises(ValueError, match="directions"):
                r.certificate(
                    np.rint(plane * r.SCALE).astype(int).tolist(),
                    r.LIMITS[i],
                )
            with pytest.raises(ValueError, match="exclusion"):
                r.certificate(np.rint(x * r.SCALE).astype(int).tolist(), 25)


def test_compact_word_mean_allowance():
    raw = saved("seam_pulses")
    for d in raw["homes"].values():
        blank = paths.unpack(d["blank"], raw["digits"])
        a, b = paths.decode(paths.unpack(d["cases"], raw["digits"]) / blank)
        assert abs(blank[0, 1]) > 0.459 and abs(blank[1, 1]) > 0.211
        assert abs(a[:, 6:12, 0, 1]).min() > 0.363
        assert abs(b[:, 6:12, 0, 1]).max() < 0.57
    eps = 1e-8
    v = np.array([0.459, 0.211])
    d1, d2 = eps * (1 + 1 / v) / (v - eps)
    da, db = (4 * d1 + d2) / np.sqrt(8), np.sqrt(3) / 2 * (2 * d1 + d2)
    assert da < 2e-7 and db < 3.6e-7
    lo = 0.363
    assert (db + 0.57 * (2 * da / lo + (da / lo) ** 2)) / (2 * (lo - da) ** 2) < 4e-6


def test_motion_from_unoriented_ranges():
    from scipy.spatial.distance import pdist, squareform

    from .seam_rank import velocities

    for lab in saved("seam_paths")["estimates"].values():
        p = np.array(lab["positions"]).transpose(1, 0, 2)
        a, b, c, d = [squareform(pdist(t) ** 2) for t in p]
        x, v, e = velocities((a, b, c))
        assert abs(e - d).max() < 2e-7
        assert abs(pdist(x + 4 * v) ** 2 - pdist(p[3]) ** 2).max() < 1e-6
        # Motionless and two independently moving directions
        # violate the nonzero rank-one hypothesis.
        with pytest.raises(ValueError, match="rank one"):
            velocities((a, a, a))
        altered = p.copy()
        altered[:, 0, 0] += np.array([0.0, 0.25, 0.5, 1.0])
        with pytest.raises(ValueError, match="rank one"):
            velocities([squareform(pdist(t) ** 2) for t in altered[:3]])
