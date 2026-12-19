"""Replay the sealed detector comparisons and challenge the interval calculation."""

import json
from math import acos, exp, pi, sqrt

import numpy as np
import pytest
from scipy.integrate import quad

from ..passage import phase, read, settle
from ..radial import project
from . import depth, verify


def test_all_histories():
    result = depth.report()
    expected = json.loads((depth.HERE / "result.json").read_bytes())
    for k in (
        "plan",
        "calibration",
        "observations",
        "depth",
        "threshold",
        "measured_matrix_radii",
    ):
        assert result[k] == expected[k]
    for level, n in (("L3", 127), ("L2", 217)):
        group = result["panels"][level]
        old = expected["panels"][level]
        assert group["n"] == n == sum(s["n"] for s in group["starts"].values())
        assert group["modes"] == old["modes"]
        for key, s in group["starts"].items():
            assert s["gain"] == pytest.approx(old["starts"][key]["gain"], abs=1e-10)
            assert (
                max(s[k] for k in ("matrix_error", "modal_error", "reference_error"))
                < 1e-8
            )
        for name in ("calibrated", "unit"):
            q = group[name]
            assert not q["excluded"]
            assert q["possible"] == old[name]["possible"]
            assert q["inside"] == old[name]["inside"]
            assert any(a <= 0.871 <= b for a, b in q["inside"])
            for row, ref in zip(q["examples"], old[name]["examples"], strict=True):
                assert row == pytest.approx(ref, rel=1e-8, abs=1e-8)
            assert q["examples"][-1]["log"] > depth.LIMIT


def test_exact_peaks_and_aliases():
    # Unit response at nu=2 gives s=2/3. A second peak is one half-period away.
    n = 24
    hand = depth.Hand(
        np.full(n, 0.5),
        np.full(n, 0.5),
        np.tile([0, 8 * pi / 3], (n, 1)),
        np.ones(n),
        np.array([1.0, 2.0]),
    )
    run = depth.Comparison(hand, np.ones(n))
    report = run.enclose()
    floor = (1 - depth.PAD) * exp(-depth.LIMIT / n) - depth.PAD
    half = acos(sqrt(floor)) / (2 * pi)
    for centre, outer, inner in zip(
        (1 / 6, 2 / 3), report["possible"], report["inside"], strict=True
    ):
        assert outer[0] <= centre - half <= inner[0] <= centre
        assert centre <= inner[1] <= centre + half <= outer[1]
        assert max(inner[0] - outer[0], outer[1] - inner[1]) < 0.001
    assert np.allclose(
        run.score([1 / 6, 2 / 3]), n * np.log((1 - depth.PAD) / (1 + depth.PAD))
    )


def test_interval_at_fractional_exponents_and_mixed_signs():
    info, tape, hands = settle.read("L2-1562001", phase.ROOT, True)
    rows = read.select(info, tape["lab"])
    frame = project.frame(info)
    h, _ = depth.predict(info, tape, rows, frame)
    assert 1 < h.nu[1] < 2 and h.weight.min() < 0 < h.weight.max()
    run = depth.Comparison(h, [int(hands[r["t"] - 1, r["j"]]) for r in rows])
    x = np.array([0.0, 0.0, 0.3, 0.87, 0.999])
    y = np.array([1e-7, 0.5, 0.39, 0.872, 1.0])
    low, high = run.bounds(x, y)
    for z in np.linspace(0, 1, 51):
        values = run.score(x * (1 - z) + y * z)
        assert np.all((low <= values) & (values <= high))
    # Arbitrary rotations inside a degenerate eigenspace must have no effect.
    v, lam, pair, group, starts, dims, nu, meta = frame
    rotation = np.eye(len(lam))
    rotation[:2, :2] = [[0.6, 0.8], [-0.8, 0.6]]
    assert dims[0] == 3
    basis = (v @ rotation, lam, pair, group, starts, dims, nu, meta)
    np.testing.assert_allclose(
        depth.coefficients(info, rows, basis), h.weight, atol=1e-10, rtol=0
    )


def test_integrated_flux_and_held_out_signs():
    info, tape, signs = settle.read("L2-1562001", phase.ROOT, True)
    rows = read.select(info, tape["lab"])
    frame = project.frame(info)
    h, _ = depth.predict(info, tape, rows, frame)
    # Integrate fields before evaluating the nonlinear detector.
    averaged = np.array(
        [
            quad(
                lambda s: 2 * s * depth.transfer(np.array([1.0, nu]), s)[1, 0],
                0,
                1,
                epsabs=1e-12,
                epsrel=1e-12,
            )[0]
            for nu in h.nu
        ]
    )
    np.testing.assert_allclose(averaged, 1, atol=1e-11, rtol=0)
    ref = json.loads(depth.CALIBRATION.read_bytes())["L2-1562001"]["rows"]
    p = h.positive((h.gain * (h.weight @ averaged))[:, None])[:, 0]
    np.testing.assert_allclose(p, [r["p"] for r in ref], atol=1e-10, rtol=0)
    actual = np.array([signs[r["t"] - 1, r["j"]] for r in rows])
    direct = verify.direct(
        info, tape, rows, project.frame(info, check=True), h.gain[0], [0.871]
    )[:, 0]
    score = np.log(np.where(actual > 0, p, 1 - p) - depth.PAD).sum()
    score -= np.log(np.where(actual > 0, direct, 1 - direct) + depth.PAD).sum()
    assert score == pytest.approx(depth.Comparison(h, actual).score(0.871)[0], abs=1e-9)
    with pytest.raises(ValueError, match="missing sign"):
        depth.Comparison(h, np.zeros_like(actual))
