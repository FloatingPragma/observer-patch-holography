"""Independent contact, all-column first-hit, calibration and curvature checks."""

import json
from math import pi

import numpy as np

from ...openwave.row_26 import signed_marks, test_mark_returns
from . import beam_tag as t


def direct_profiles():
    """Independent shift-by-two recurrence in the one-mark sector."""
    m = 154
    q = np.zeros((2 * m, 2), complex)
    q[m - 2 : m + 2] = signed_marks.guide.PILOTS
    seq = {0: q}
    for s in (1, -1):
        for k in range(1, 74):
            v = seq[s * (k - 1)]
            a = (1 - 1j * s) / 2
            for j in (0, 1) if s == 1 else (1, 0):
                swapped = np.roll(
                    np.roll(v, -j, axis=0).reshape(-1, 2, 2)[:, ::-1].reshape(-1, 2),
                    j,
                    axis=0,
                )
                v = a * v + (1 - a) * swapped
            seq[s * k] = v
    return seq, m


def test_independent_contact_replay_and_source_pairs():
    data = json.loads(t.RAW.read_text())
    seq, m = direct_profiles()
    means = {}
    gains = np.array([0.74 + 0.8j, -0.3j])[:, None] * np.array([1j, 0.43 - 0.1j])
    for centre, arm in data["launches"].items():
        labels, g = signed_marks.shape(1 / 80, 960, (int(centre) - 360) / 960)
        for obs in arm:
            n = obs["sweep"]
            x = np.sqrt(pi) * sum(
                v * np.outer(*seq[n - k].T) for k, v in zip(labels, g, strict=True)
            )
            x /= np.sqrt(1 + np.vdot(x, x).real)
            odd = np.linalg.norm(x[:, m - 1] - x[:, m]) ** 2 / 2
            transfer = t.phase(obs["B_kicks"])
            np.testing.assert_allclose(
                t.odds(transfer * gains), [odd, pi / 4], atol=2e-14, rtol=0
            )
            means[n - int(centre)] = odd
            if n == 360:
                info = obs["source_pairs"]
                part = x[:, m + 1 + np.array(info["offsets"])]
                np.testing.assert_allclose(
                    t.signals(info), part.T @ part.conj(), rtol=0, atol=2e-14
                )
                # Rebuild both products from the actual two-site observables.
                xop = np.array([[0, 1], [1, 0]])
                yop = np.array([[0, -1j], [1j, 0]])
                product = np.array([np.kron(op, xop) for op in (xop, yop)])
                for pair, (i, j) in zip(
                    info["XX_YX"],
                    zip(*np.triu_indices(10, 1), strict=True),
                    strict=True,
                ):
                    u = part[:, [j, i]]
                    state = np.zeros((4, 4), complex)
                    state[1:3, 1:3] = u.T @ u.conj()
                    state[0, 0] = 1 - np.trace(state)
                    np.testing.assert_allclose(
                        np.einsum("ij,gji->g", state, product), pair, atol=2e-15, rtol=0
                    )
            for name, offset in (("left", -1), ("right", 1)):
                region = x[:, m + 1 - 11 : m + 1 + 13]
                blank, difference = test_mark_returns.independent(offset, True, region)
                np.testing.assert_allclose(
                    np.array(obs[name])[[0, 2]],
                    (blank + difference)[:2],
                    rtol=0,
                    atol=3e-16,
                )
    assert max(abs(means[k] - means[1 - k]) for k in means) < 2e-16


def test_direct_all_columns():
    idx, k = t.echo_operator()
    # Full forced-front replay on real and imaginary pairs via the
    # quadratic terms, separate from the coloured-word computation.
    rng = np.random.default_rng(2517)
    x = rng.normal(size=(5, 24)) + 1j * rng.normal(size=(5, 24))
    blank, diff = test_mark_returns.independent(-1, True, x)
    np.testing.assert_allclose(blank[:2], t.PROMPT, atol=0, rtol=0)
    y = x[:, idx + 11]
    np.testing.assert_allclose(diff[1], np.vdot(y, y @ k.T).real, atol=2e-14)
    np.testing.assert_allclose(
        np.linalg.eigvalsh(k) * 2048, [0] * 8 + [7, 12], atol=2e-14
    )
    for i in range(10):
        assert k[i, i] > 0


def test_predict_mixture_without_identity():
    result = t.make()
    all_trials = result["trials"]
    for row in all_trials.values():
        assert abs(row["energy_forecast"] - row["independent_weighted_signs"]) < 3e-10
        assert row["max_angle_error"] < 1e-13
        trial = row["fixed_360"]
        assert abs(trial["source_pair_forecast"] - trial["direct_late"]) < 4e-16
        assert abs(trial["diagonal_only"] - trial["direct_late"]) > 1e-7
        for setting, (_, delay, check) in trial["mean_residual_seventh_error"].items():
            assert abs(check) < 1e-13
            assert abs(delay - (0.5 if setting == "late_display" else 0)) < 1e-13
    assert (
        abs(
            all_trials["central"]["energy_forecast"]
            - all_trials["balanced"]["energy_forecast"]
        )
        < 1e-13
    )
    assert (
        all_trials["central"]["fixed_360"]["direct_late"]
        > 140 * all_trials["balanced"]["fixed_360"]["direct_late"]
    )


def test_twin_and_held_gate():
    a, d = 0.003, 0.25
    data = np.convolve([1 - a, a], [1 - d, d])
    np.testing.assert_array_equal(data, np.convolve([1 - d, d], [1 - a, a]))
    for x, y in ((a, d), (d, a)):
        f = t.PROMPT * x / (1 - x)
        np.testing.assert_allclose(t.radar(data, f)[1:], [2 * y, 0], atol=1e-14)
    # Same total and centroid, wrong response at seven.
    changed = data + np.array([0.01, -0.02, 0.01])
    assert abs(t.radar(changed, t.PROMPT * a / (1 - a))[2] - 0.01) < 1e-14


def test_all_display_bins():
    rng = np.random.default_rng(27183)
    for f in (0, 1e-6, 12 / 2048):
        d, e = rng.dirichlet(np.ones(12), 2)
        k = np.array([t.PROMPT, 0, f])
        h, g = np.convolve(d, k), np.convolve(e, k)
        np.testing.assert_allclose(
            t.deconvolve(0.43 * h, f), np.r_[d, 0.0, 0.0], atol=2e-16
        )
        assert np.abs(d - e).sum() <= 2.2 * np.abs(h / h.sum() - g / g.sum()).sum()
    # Sharpness follows by alternating the two laws on successive even writes.
    d = np.tile([1.0, 0, 0, 0], 2048) / 2048
    e = np.roll(d, 2)
    k = np.array([8.0, 0, 3.0]) / 11
    ratio = np.abs(d - e).sum() / np.abs(np.convolve(d - e, k)).sum()
    assert 2.19 < ratio <= 2.2


def test_static_curvature_independent():
    """Compute angular Weyl from the static radial curvature, by complex step."""
    data = t.make()["conditional_optics"]

    def kernel(A, B, r):
        step = 1e-18j
        h = 1 - r * r
        c = 1 / (r * h)
        F = h - 2 * step * (B / r + (A - B) * r)
        fp = -2 * r + 2 * step * (B / r**2 - (A - B))
        n1 = -r / h + step * A * (1 - 3 * r * r) * c**2
        n2 = -(1 + r * r) / h**2 - step * A * (
            6 * r * c**2 + 2 * (1 - 3 * r * r) ** 2 * c**3
        )
        scalar_half = -F * (n2 + n1 * n1) - fp * n1 / 2
        angular = ((1 - F) / r**2 + (fp / 2 + F * n1) / r + scalar_half) / 3
        return h * angular.imag / step.imag

    for r in (0.25, 0.375, 0.5):
        for A, B in ((1, 1), (0.43, -0.37), (0.5, -0.5)):
            np.testing.assert_allclose(
                kernel(A, B, r), (1 - r * r) * (A + B) / r**3, atol=1e-13
            )
    for metric in data["controls"]:
        A, B = metric["A_B"]
        np.testing.assert_allclose(
            kernel(A, B, 0.25), 120 * metric["outer_D"], atol=1e-13
        )
        np.testing.assert_allclose(kernel(A, B, 7 / 17), metric["held_Z"], atol=1e-13)
        np.testing.assert_allclose(
            metric["held_Z"], (68 / 343) * metric["central_Z"], atol=1e-13
        )
        if not metric["central_Z"]:
            assert metric["inner_D"] * metric["volume_over_4pi"] < 0
            assert metric["fractional_radar_difference"] != 0
