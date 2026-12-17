"""Separate spectral, sampling, cut and null checks for the angular inverse."""

import json
from math import exp, pi, sqrt

import numpy as np

from model.executable_model.carrier import CELL_SEAMS

from . import compass_map
from . import sky_inverse as inv
from .test_motion import same, saved


def test_receipt_and_rates():
    raw = saved("sky_inverse")
    receipt = saved("sky_corner")
    same(json.loads(json.dumps(inv.make())), raw)
    # Reconstruct the one-stock probabilities independently by spectral
    # projectors. The three apertures at P have native names 0,2,8.
    a = np.zeros((12, 12))
    for i, j in CELL_SEAMS:
        a[i, j] = a[j, i] = 1
    I = np.eye(12)
    eig = [5, sqrt(5), -1, -sqrt(5)]
    u = np.zeros_like(I, complex)
    for x in eig:
        p = I
        for y in eig:
            if x != y:
                p = p @ (a - y * I) / (x - y)
        if x == sqrt(5):
            native = 4 * p
        u += np.exp(-5j * pi * (5 - x) / 12) * p
    prob = abs(u[:, [0, 2, 8]]) ** 2
    sep = np.max(abs(prob[:, None, :] - prob), axis=-1)
    assert sep[~np.eye(12, dtype=bool)].min() > 0.019
    shots = raw["attempts"]
    assert 2 * (2 * 12 * 3 * 9) * exp(-2 * shots * (inv.EPS - 1e-12) ** 2) < 1e-12
    teams = json.loads(compass_map.RAW.read_bytes())["teams"]
    for key, data in raw["teams"].items():
        gram, ports = inv.register(teams[key])
        assert ports == data["anchor_ports"]
        signatures = native[:, [0, 2, 8]]
        delta = np.max(abs(gram[:, None, ports] - signatures), axis=2)
        order = delta.argmin(axis=1)
        assert delta.min(axis=1).max() < 1e-12 and len(set(order)) == 12
        p = prob[order]
        assert np.max(abs(np.array(receipt["direct"][key]) / shots - p)) < inv.EPS
        # Derive the cut offsets as one-dimensional displacements on
        # the target ray. No random draws or simulator code are reused.
        for b, corner in enumerate(inv.CORNERS):
            t = inv.SLOPES[corner.astype(bool)]
            m = inv.KNOTS - sum(t / (1 - t))
            length = sum(1 / (1 - t))
            assert np.min(m - length) > 0.99
            s = m[:, None, None] + length * native[order][:, order]
            ideal = (
                sum(
                    np.interp(
                        s[:, :, j], [3, 4, 5, 6, 7], np.r_[0, p[j], 0], left=0, right=0
                    )
                    for j in range(12)
                )
                / 12
            )
            observed = np.array(receipt["corners"][key])[:, :, b].T / shots
            assert np.max(abs(observed - ideal)) < inv.EPS
        assert np.max(abs(np.array(data["recovered"]) - p)) < 960 * inv.EPS
        assert data["direct_error"] < 961 * inv.EPS
    assert (
        raw["discrepancy"] < 1920 * inv.EPS and raw["exchange_K_V_discrepancy"] > 0.57
    )


def test_arbitrary_pulses_and_bound():
    # No stochasticity, stock symmetry or knowledge of the response law
    # needed. Even adversarially unrelated tap values invert.
    gram = inv.register(saved("compass_signals")["teams"]["P"])[0]
    taps = np.random.default_rng(52).uniform(size=(12, 3))
    s = inv.delays(gram)
    y = (
        sum(
            np.interp(s[..., j], [3, 4, 5, 6, 7], np.r_[0, taps[j], 0], left=0, right=0)
            for j in range(12)
        )
        / 12
    )
    assert np.max(abs(inv.invert(y) - taps)) < 2e-13
    # Aligned corner errors attain the stated worst case.
    dx = inv.invert(y - inv.EPS * inv.SIGNS) - taps
    assert np.max(abs(dx - inv.EPS * np.array([960, 384, 96]))) < 2e-13
    for t in gram:
        assert np.max(abs((1 + t) * (5 * t * t - 1) / 8 - (t == 1))) < 1e-14


def test_window_ambiguity():
    gram = inv.register(saved("compass_signals")["teams"]["T"])[0]
    _, _, v = np.linalg.svd(gram)
    n = 2 * v[:3].T
    # Check moment cancellation for every cut, beyond the sampled ones.
    a = (5 * gram**3 - 3 * gram) / 2
    assert np.max(abs(a.sum(0))) < 1e-13
    assert np.max(abs(a @ n)) < 1e-13
    assert np.max(abs(np.einsum("ij,jk,jl->ikl", a, n, n))) < 1e-13
    assert np.linalg.matrix_rank(a) == 3
    assert inv.obstruction(gram)["degree_ranks"] == [1, 4, 9, 12]
    # A known pulse end breaks this degeneracy.
    s = inv.delays(gram)
    with_blank = (a[0] * s**2 / 200 * (s < 7)).mean(-1)
    assert np.max(abs(with_blank)) > 0.005
