"""Audit local clocks against direct calculations on the delivered columns."""

import json
from pathlib import Path

import numpy as np
from scipy.stats import binom, t as student

from model.candidate_laws.unison.round_screen import receive
from model.candidate_laws.unison.round_screen.spectra.identification import (
    exposure, local, width,
)


def contains(sets, value):
    return any((a is None or value >= a) and (b is None or value <= b)
               for a, b in sets)


def test_quadratic_inversion_retains_rays_and_all_real_answers():
    rng = np.random.default_rng(429)
    for count in (2, 8, 77):
        for size in (0., .3, 10.):
            x, y = rng.normal(size=(2, count))
            y += size
            region = exposure.intervals(x, y, .01)
            labels = np.linspace(-12, 12, 500)
            error = x - labels[:, None] * y
            stat = abs(error.mean(axis=1)) * np.sqrt(count) / error.std(axis=1, ddof=1)
            np.testing.assert_array_equal([contains(region, h) for h in labels],
                                          stat <= student.isf(.005, count-1))
    rays = exposure.intervals(np.ones(4), np.array([1., -1., 1., -1.]), .1)
    assert len(rays) == 2 and rays[0][0] is None and rays[1][1] is None
    assert not contains(rays, 0)
    assert exposure.intervals([8.], [1.], .01) == [[None, None]]


def test_projected_drift_cancels_even_with_arbitrary_incoming_rates():
    rng = np.random.default_rng(30)
    matrix = np.array([[1., -2., 0.], [1., 0., -3.], [0., 2., -3.]])
    rate = rng.normal(size=(99, 3)) * np.arange(99)[:, None]
    for h in (-.55, .28, 1.1):
        x, y = exposure.project(rate, h * rate @ matrix.T, matrix)
        np.testing.assert_allclose(x, h*y, atol=1e-12)
    # A change in the current rate changes the regressor, never its own sign weight.
    changed = rate.copy()
    changed[7] *= -1
    x, y = exposure.project(rate, rate @ matrix.T, matrix)
    xx, yy = exposure.project(changed, rate @ matrix.T, matrix)
    assert xx[6] == x[6] and yy[6] == -y[6] and xx[7] == -x[7]


def test_single_home_integral_directly_from_its_own_sides():
    log, tape, signs, _ = receive.both_with_hands(1803)
    faces = log["faces"]
    home, y, values = local.sweeps(faces, tape, signs)
    edges = sorted({tuple(sorted((p, q))) for row in faces
                    for p, q in zip(row, row[1:] + row[:1])})
    for i in [0, len(faces)-1]:
        selected = np.flatnonzero(home == i)
        marked = np.flatnonzero(signs[:, i])
        assert len(selected) > 0
        np.testing.assert_array_equal(y[selected], signs[marked[1:], i])
        expected = []
        for first, last in zip(marked[:-1], marked[1:], strict=True):
            total = 0.
            for j in range(first+1, last+1):
                top = bottom = 0.
                for k, (a, b) in enumerate(edges):
                    if a in faces[i] and b in faces[i]:
                        dy = tape["rate"][j, a, 1] - tape["rate"][j, b, 1]
                        dz = tape["close"][j, k] - (tape["lo"][j, k] + tape["hi"][j, k])/2
                        top += dy * dz
                        bottom += dy * dy
                total += max(-1, min(1, top/bottom))
            expected.append(total)
        np.testing.assert_allclose(values["field"][selected], expected, atol=1e-12)
    # Outcomes are used for scoring alone. Changing them preserves all integration.
    changed = local.sweeps(faces, tape, -signs)[2]
    np.testing.assert_array_equal(values["field"], changed["field"])
    np.testing.assert_array_equal(local.integrand(np.ones((4, 3)), np.zeros((4, 3))), 0.)


def test_one_sided_limits_agree_with_exact_binomial_tails():
    for k in (0, 1, 16, 29, 30):
        result = width.angle(np.where(np.arange(30) < k, 1, -1), risk=.002)
        p_max = (1 + np.cos(result["lower"]))/2
        p_min = (1 + np.cos(result["upper"]))/2
        if k < 30:
            np.testing.assert_allclose(binom.cdf(k, 30, p_max), .002)
        if k:
            np.testing.assert_allclose(binom.sf(k-1, 30, p_min), .002)
    empty = width.angle(np.array([]))
    assert empty["lower"] == 0 and empty["upper"] == np.pi


def test_width_bound_with_integrated_rates_including_displaced_origins():
    # Integrate the actual clock instead of using the derivative ratio.
    n = 8
    for fixed, k in ((True, 3), (False, 5)):
        for half in ([np.pi/2] if fixed else [.5, 1., 2., 2.9, np.pi-1e-5]):
            for fraction in (.3, .7, .99):
                delta = fraction * half / (n*k)
                for bias in (-.97, -.5, 0., .5, .97):
                    centre = bias * (half - k*n*delta)
                    q = np.arange(-k*n, k*n + 1) * delta - centre
                    phase = np.log(np.sin((q+half)/2) / np.sin((half-q)/2))
                    angles = np.diff(phase)
                    w = n//2
                    left = dict(upper=angles[:w].min())
                    right = dict(upper=angles[-w:].min())
                    middle = dict(lower=angles[k*n-w:k*n+w].max())
                    limit = width.bound([left, right], middle, k, n, fixed)
                    assert limit >= delta - 1e-9
    assert width.bound([{"upper": .53}]*2, {"lower": .52}, 3, 8, True) < .02


def test_width_reader_replays_delivered_signs_and_rates():
    log, tape, signs, receipts = receive.both_with_hands(1803)
    file = Path(__file__).with_name("width.json")
    result = next(row for row in json.loads(file.read_bytes())["runs"]
                  if row["run"] == "L2-1803")
    assert result["active"] == receipts["first"]["active_sha256"]
    replay = width.assess(log["level"], tape, signs)
    np.testing.assert_allclose(result["pin"], replay["pin"], atol=1e-12)
    for case in ("pi_width", "free_width"):
        np.testing.assert_allclose(result[case]["limit"], replay[case]["limit"])
        for group in ("left", "middle", "right"):
            for name in ("plus", "n"):
                assert replay[case][group][name] == result[case][group][name]


def test_odd_axis_is_a_distinct_detector_and_uses_its_own_monotone_branch():
    signs = np.array([1]*100 + [-1]*300)
    bound = width.angle(signs, odd=True)
    assert 0 < bound["lower"] < np.pi/6 < bound["upper"] < np.pi/2
    assert width.angle(signs)["lower"] > np.pi/2
    # A missing read must break both adjacent intervals.
    hands = np.ones((13, 4), dtype=int)
    hands[1, 1] = 0
    assert width.panel(hands, 2, 3)["left"]["n"] == 2
    assert width.panel(hands, 2, 3, odd=True)["left"]["n"] == 1


def test_published_limits_against_count_tails_and_direct_derivative_ratio():
    root = Path(__file__).parent
    records = json.loads((root / "width.json").read_bytes())
    original = json.loads((root / "local.json").read_bytes())
    assert records["risk"] == .05/(20*25)
    primary = [r for p in original["levels"] for r in [p["calibration"], *p["tests"]]]
    for row, source in zip(records["runs"], primary, strict=True):
        assert (row["run"], row["manifest"], row["active"]) == (
            source["run"], source["manifest"], source["active"])
        level = int(row["run"][1])
        n = 2**level
        for key in ("pi_width", "free_width", "odd_pi", "odd_free"):
            panel = row[key]
            fixed = "pi" in key
            k = 3 if fixed else 5
            if panel is None:
                assert n < 2 or row["writes"] < 2*k*n+1
                continue
            assert panel["constant"] is not None
            if level != 4:
                continue
            # At the optical lower limit both hypotheses must fail unless
            # at least one sign group violates its one-sided probability bound.
            step = row["optical_lower"]
            ratio = ((np.cos(.5*n*step) + int(not fixed)) /
                     (np.cos((k-.5)*n*step) + int(not fixed)))
            lo = panel["middle"]["lower"]
            hi = max(panel[name]["upper"] for name in ("left", "right"))
            assert hi < lo * ratio and panel["limit"] < step
            for name in ("left", "right", "middle"):
                group = panel[name]
                x = group["lower" if name == "middle" else "upper"]
                p = (1 - np.sin(x) if key.startswith("odd") else 1 + np.cos(x))/2
                prob = (binom.cdf(group["plus"], group["n"], p) if name == "middle"
                        else binom.sf(group["plus"] - 1, group["n"], p))
                np.testing.assert_allclose(prob, records["risk"], atol=1e-10)
