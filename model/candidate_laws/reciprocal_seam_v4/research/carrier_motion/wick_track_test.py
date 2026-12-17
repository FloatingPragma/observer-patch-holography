"""Independent full checks of the finite fourth contrast and limiting counts."""

from math import cos, pi, sin, tan

import numpy as np
import pytest

from . import wick_release
from . import wick_track as app
from .test_motion import same, saved


def test_report():
    d = app.make()
    same(d, saved("wick_track"))
    assert d["frequency_risk"] < 1.01e-12
    assert d["cross_position_gap_to_five"] < 3.2e-10
    for team in d["teams"].values():
        assert team["field"]["worst_mean_gap"] < 2.8e-10
        assert team["field"]["max_square"] < 2.6e-10
        assert team["field"]["wrong_companion_excluded"] == 11
        assert team["counts"]["excluded_reflected_stationary_centred"] == [11, 9, 8]
        assert team["counts"]["max_error"] < 7.05e-6
        assert max(team["counts"]["count_only_gaps"]) < 5.55e-6


def reference(mark, arm, degree=8):
    # Independently evaluate the exact product, without coherent Dyson
    # amplitudes. Spacelike slot inputs are correlated Gaussians.
    n = 192
    delay = 102 * arm
    x = 2 * pi * np.arange(n) / n
    m = 4 * (
        np.sin(x / 2) ** 2
        + np.sin(x[:, None] / 2) ** 2
        + np.sin((x[:, None] - x) / 2) ** 2
    )
    m[0, 0] = 1
    u = np.sqrt(m * (1 - m / 36))
    angle = 2 * np.arcsin(np.sqrt(m) / 6)
    terms = 36 * np.sin(x[:, None] / 2) ** 2 / u
    cov = np.fft.fft2(terms).real / n**2
    late = np.fft.fft2(terms * np.cos(angle * delay)).real / n**2
    sites = [(0, -8), (0, 0), (0, 8), (64, 64) if arm else (0, 16)]
    sigma = np.zeros((4, 4))
    for i, (a, b) in enumerate(sites):
        for j, (c, d) in enumerate(sites):
            sigma[i, j] = (late if max(i, j) == 3 and i != j else cov)[a - c, b - d]
    grid, w = wick_release.gaussian(degree)
    ids = np.indices((degree,) * 4).reshape(4, -1)
    f = np.linalg.cholesky(sigma) @ grid[ids]
    weights = np.prod(w[ids], axis=0)
    theta = angle[1, 0]

    def response(f, t):
        p, d, *_ = wick_release.occupation(f)
        return p * cos(theta * t) + (p - 2 * d) * tan(theta / 2) * sin(theta * t)

    first = np.prod(response(f[:3], mark), axis=0)
    fourth = (response(f[-1], mark + delay) + response(-f[-1], mark + delay)) / 2
    return 24 * (-1) ** arm * (weights @ (first * fourth))


def test_four_physical_responses():
    d = saved("wick_track_source")
    for rows in d["surface"].values():
        for row in rows:
            c, *_ = app.contrast(row)
            for arm, value in enumerate((c.imag, c.real)):
                assert abs(reference(row["writes"], arm) - value) < 3e-10


def test_held_questions_never_enter_reconstruction():
    d = saved("wick_track_source")
    records = d["surface"]["L"]
    sol = app.infer(records[0])
    for x in records[1:]:
        x["companion"].reverse()
    with pytest.raises(ValueError, match="held field"):
        app.controls(records, sol)
    data = d["limiting_counts"]["L"]
    for s in data:
        for counts in s["draws"]:
            counts[1], counts[2] = counts[2], counts[1]
    with pytest.raises(ValueError, match="held count"):
        app.forecast(data, d["shots"], "L", sol)
    same(app.infer(records[0]), sol)


def test_common_gain_and_missing_reference():
    row = saved("wick_track_source")["surface"]["R"][0]
    base = app.infer(row)
    for key in ("references", "main", "companion"):
        row[key] = -3 * np.array(row[key])
    same(app.infer(row)["velocities"], base["velocities"])
    row["references"] *= 0
    with pytest.raises(ValueError, match="unresolved"):
        app.infer(row)


def test_counts_normalization_and_reserves():
    d = saved("wick_track_source")
    solutions = saved("wick_track")["teams"]
    for h, rows in d["limiting_counts"].items():
        report = solutions[h]
        s, t = np.array(report["release_weights"]).T
        total = (2 + s * s + t * t) / 3
        for row in rows:
            p = np.array(row["draws"]) / d["shots"]
            hit = p[:, 1] + p[:, 2]
            assert max(abs(p[:, 0] - np.exp(-total))) < app.FREQ
            assert max(abs(hit - (total - 1 / 3) * np.exp(-total))) < 2 * app.FREQ
            assert max(abs(p[:, 3] - np.exp(-total) / 3)) < app.FREQ
        assert max(abs(np.array(report["velocities"]))) > 0.49999
        assert max(abs(np.array(report["offsets"]))) > 0.49999


def test_count_only_fractions_and_a_permuted_panel():
    raw = saved("wick_track_source")
    for home in ("L", "R"):
        solution = app.infer(raw["surface"][home][0])
        x, e = app.invert_counts(raw["limiting_counts"][home], raw["shots"], home)
        report = app.agree(x, e, solution)
        assert max(report["max_component_gaps"]) < 9.62e-6
        assert max(report["combined_allowances"]) < 0.000233
        with pytest.raises(ValueError, match="different fractions"):
            app.agree(np.roll(x, 1, axis=1), e, solution)
