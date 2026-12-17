"""Independent clocks, arrival probabilities and transported detector spectra."""

from copy import deepcopy
from math import cos, exp, factorial, pi, sin, sqrt

import numpy as np
import pytest
from scipy.integrate import quad

from . import arm_lengths as r
from . import joint_audit

RAW = r.read(r.RAW)
OUT = r.read(r.HERE / "arm_lengths.json")


def test_replay():
    assert OUT == r.make()
    assert OUT["entries"] == 323
    assert OUT["sampling_bound"] < 5e-21
    assert OUT["global"]["max_calibration_error"] < 0.00085
    assert OUT["global"]["max_loop_norm"] < 0.00267
    for report in OUT["stars"].values():
        assert report["held"]["worst_including_errors"] < 0.000411
        assert report["least_gap_one_arm_five_percent_longer"] > 0.00752
        assert report["wrong_pool_gap"] > 0.2995
        assert report["max_quiet_tail"] < 0.00000448


def test_mixed_readouts_do_not_open_the_selector(monkeypatch):
    raw = deepcopy(RAW)
    raw.pop("opened_after")
    read = r.read
    monkeypatch.setattr(r, "read", lambda p: raw if p == r.RAW else read(p))
    assert r.make() == OUT
    for items in raw["rows"].values():
        del items[1]["arrivals"]
        q, e = r.readings(items[1])
        assert all(v.lo > 0 for v in q.values()) and e < 0.00000448


def test_unresolved_sign_and_vacant_arm():
    one = deepcopy(RAW["rows"]["P"][0])
    for v in one["spectra"]["W"]:
        v[1] = v[0]
    with pytest.raises(ValueError, match="No resolved"):
        r.readings(one)
    q, _ = r.readings(RAW["rows"]["P"][0])
    p = r.terminals("P", one)
    p["W"] = r.ZERO
    with pytest.raises(ValueError, match="unpopulated"):
        r.calibration(q, p, "K")


def test_analytic_crossing():
    # Adaptive integral against an ordinary normal instead of Hermite
    # quadrature of the two-level matrix exponential.
    g = pi / 4

    def integrand(z):
        w = np.hypot(g, (sqrt(18) * z - 0.5) / 108)
        return (g * sin(w) / w) ** 2 * exp(-z * z / 2) / sqrt(2 * pi)

    p, err = quad(integrand, -12, 12, epsabs=2e-14, epsrel=2e-14)
    assert err < 3e-14
    assert (1 / 9 + 3 * 6 / 32) ** 72 * factorial(36) / (2**36 * factorial(72)) < 4e-86
    for a, series in RAW["rows"].items():
        for trial, weights in zip(series, RAW["opened_after"][a], strict=True):
            assert abs(trial["arrivals"][a] / r.N + p - 1) < r.EPS
            for b, w in weights.items():
                expected = p * w / sum(weights.values())
                assert abs(trial["arrivals"][b] / r.N - expected) < r.EPS
                raw, _ = r.flux(trial["spectra"][b])
                assert raw.lo <= expected <= raw.hi


def test_filter_identity():
    for x in np.linspace(-20, 20, 161):
        k = 1 / 32
        result = sum(
            float(a) * (sin(j * k * x) - sin(j * k * (x - 1))) / (2 * sin(j * k / 2))
            for j, a in enumerate(r.A, 1)
        )
        assert abs(result - 1 + 0.4 * (1 - cos(k * (x - 0.5))) ** 3) < 3e-14


def test_held_release():
    # Independent ordered-products and moment nodes from the earlier
    # forward audit. Trailing inactive visits preserve terminal charge.
    survey = joint_audit.survey()
    _, _, modes, means, shifts = survey
    drift = 2 * joint_audit.CHI
    assert drift * np.linalg.norm(modes[:3], axis=-1).max() < 0.1
    assert np.max(np.abs(means["P"][:3])) <= 2
    assert np.linalg.norm(modes[:4], axis=-1).max() * 3 / 32 < 1.25
    assert (
        sum(
            max(
                drift * np.linalg.norm((v - shifts["P"]) @ modes[t])
                for v in shifts.values()
            )
            for t in range(3)
        )
        < 1.5
    )
    budget = joint_audit.bound() * 6 / 8 / (1 + joint_audit.G**2 / 2) ** 2
    assert 5 * budget / 2 < r.QUADRATURE
    order = [["PK"], ["PV"], ["PW", "VX"], [], []]
    for x, n in RAW["passage"]["final_counts"].items():
        probs, _ = joint_audit.integral(survey, "P" + x, order)
        assert np.max(abs(1 - probs[:, 0] - n / r.N)) < float(r.EPS)
    result = OUT["native"]
    assert result["max_population_error"] < 0.000063
    assert result["max_centroid_error"] < 0.0000415
    assert result["uncorrected_population_gap"] > 0.481
    assert result["five_percent_extra_second_leg_gap"] > 0.0062


def test_signed_moment_with_earlier_history(monkeypatch):
    # Replace only the terminal insertion in an independent integral.
    # Zero modes after the stop make the unused drives scalar phases.
    graph, edges, modes, means, shifts = joint_audit.survey()
    base = [["PK"], ["PV"], ["PW", "VX"]]

    def integral(edge, steps, cut, k):
        mm = modes.copy()
        mm[steps:-1] = 0
        mu = deepcopy(means)
        u, v = edges.index("PW"), edges.index(edge)
        mm[-1, u] = modes[cut, v]
        n = 0.0
        for b in "PKVWX"[: (steps + 1 if steps < 3 else 5)]:
            delta = shifts[b] - shifts["P"]
            mu["P"][-1, u] = means["P"][cut, v] + delta[v] - delta[u]
            bins, _ = joint_audit.integral(
                (graph, edges, mm, mu, shifts),
                "P" + b,
                base[:steps] + [[]] * (5 - steps),
            )
            n += sum(bins[1, 1:3]) - sum(bins[1, 3:])
        return n

    for edge in ("PW", "VX"):
        for k, rows in enumerate(RAW["passage"]["interrupted_copies"][edge], 1):
            monkeypatch.setattr(joint_audit, "THETA", k / 32)
            for i, steps, cut in [(0, 2, 2), (1, 3, 2), (3, 3, 3)]:
                assert abs(
                    integral(edge, steps, cut, k) - (2 * rows[i] / r.N - 1)
                ) < 2 * float(r.EPS)


def test_loop_scales():
    chart = OUT["scale_freedom"]
    assert chart["stations"] == chart["distinct"] == 772 and chart["links"] == 975
    assert chart["independent_cycles"] == 204 and chart["level_counts"] == {
        "0": 386,
        "1": 386,
    }
    arms = OUT["directions"]
    for scales in ([1, 1, 1], [2, 3, 5], [19, 2, 1]):

        def walk(keys, scales=scales):
            return sum(np.array(arms[e]) * scales for e in keys)

        assert np.array_equal(walk(["PV", "VX", "XT"]), walk(["PW", "WY", "YT"]))
