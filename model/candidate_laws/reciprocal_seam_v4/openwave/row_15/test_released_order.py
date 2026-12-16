"""Receiver calibration, launch controls and delayed reports on the two nines."""

import json

import numpy as np

from . import released_order as r


def test_first_matching_is_blind_and_a_second_can_read_the_phase():
    g, x, q = r.apparatus(5)
    w, _, _, cuts = g.data
    assert q == 3
    assert set(cuts[:, 8]) == {-1, 0, 3}
    assert (cuts[:, :9] ** 2).sum(1).max() + q * q == 208
    arms = x[:, [0, 2]]
    assert np.max(abs(arms[:, 0] * arms[:, 1])) == 0
    # A disjoint matching can move the vacancy by at most one neutral rank.
    rank = np.cumsum((w == 0) | (w == 4), axis=1)[w == 0] - 1
    for swap, ix in g.gates:
        assert np.max(abs(rank - rank[ix])) == 1
        assert abs(np.vdot(arms[:, 0], swap @ arms[:, 1])) < 1e-13
    for edges in r.n.s.LAYERS:
        first = g.layer(edges) @ arms
        assert np.max(abs(first[:, 0] * first[:, 1])) < 1e-13
        assert abs(np.vdot(arms[:, 0], g.generator(edges) @ arms[:, 1])) < 1e-13
    # Separate supplied control. Keep the three last neutral sites, swap
    # the first two fully, then read the sign on the last two.
    keep = np.repeat(np.all((w[:, 7:] == 0) | (w[:, 7:] == 4), axis=1), 5)
    moved = g.gates[7][0] @ (arms * keep[:, None])
    assert abs(np.linalg.norm(moved[:, 0]) ** 2 - 0.0016337165) < 1e-8
    assert np.linalg.norm(g.gates[8][0] @ moved - moved[:, ::-1]) < 1e-12


def test_calibration_and_indistinguishable_alternative():
    for c in [4, 5]:
        rates, cut, words = r.release(c)
        k = c - 2
        series = words[:, 0]
        channels = cut[None] if k == 2 else rates
        coeff, err, sing = r.decode(channels, series)
        assert min(sing) > 0.00079 and len(sing) == 1 + (k - 1) ** 2
        assert max(abs(coeff[:, 1:]).sum(1)) < (16.1 if k == 2 else 291)
        assert np.max(abs(err)) < 1e-11
        sym = np.ones((k, k)) / k
        for op in [*channels, *series]:
            assert np.max(abs(sym @ op - op @ sym)) < 1e-11
        if k == 3:
            for stop in (rates[:2], rates[2:]):
                _, lost, _ = r.decode(stop, series)
                # Opposite normalized residuals around I/3 give two mixtures.
                for missing, d in zip(lost, series, strict=True):
                    off = missing / (3 * np.linalg.norm(missing))
                    assert np.linalg.eigvalsh(np.eye(k) / 3 + off)[0] >= -1e-12
                    assert np.linalg.eigvalsh(np.eye(k) / 3 - off)[0] >= -1e-12
                    assert abs(np.trace(off)) < 1e-11
                    assert max(abs(np.trace(stop @ off, axis1=1, axis2=2))) < 1e-11
                    assert np.trace(2 * d @ off).real > 0.03


def test_single_end_distribution_with_known_populations():
    rates, _, means = r.release(5)
    # At a fixed first/last diagonal the two real unknowns are one coherence.
    # The late and early duration means are independent linear functionals.
    a = rates[2:, 0, 2]
    b = means[:, 0, 0, 2]
    channels = np.column_stack((a.real, a.imag))
    targets = np.column_stack((b.real, b.imag))
    assert np.linalg.svd(channels, compute_uv=False)[-1] > 0.00195
    assert abs(np.linalg.det(targets)) > 0.00030
    weights = np.linalg.solve(channels.T, targets.T).T
    assert np.all(abs(weights).sum(1) < [34.3, 90])
    assert np.max(abs(weights @ a - b)) < 1e-12
    signed = 3 * a[1] - a[0]
    assert min(abs((b / signed).imag)) > 1


def test_delayed_profile_and_phase_controls():
    ref = r.release(4)
    pos = r.release(5)
    for block in (ref, pos):
        d, squares, odd, core, two, four, tags = block[2].swapaxes(0, 1)
        assert np.max(abs(d - squares / 108 - np.pi / 2 * odd)) < 1e-11
        assert np.linalg.eigvalsh(core).min() > 0.0055
        assert np.linalg.eigvalsh(four).min() > 0.13
        assert np.linalg.eigvalsh(tags).min() > 0.19
        if block is ref:
            assert np.linalg.eigvalsh(two).max() < -0.153
        else:
            assert np.linalg.eigvalsh(two).min() > 0.092
    beta, interval = r.witness(pos, ref)
    gap = ref[2][:, 0, -1, -1].real
    for sign in (1, -1):
        v = np.array([1, 0, sign]) / np.sqrt(2)
        assert min(sign * (gap - r.read(v, pos[2][:, 0]))) > 0.047
        threshold = interval - beta[:, None] * r.read(v, pos[1])
        assert min((sign * threshold).min(1) - beta * 0.0005) > 0.007
        u = np.array([1, 0, sign * 1j * np.sqrt(3)]) / 2
        assert abs(abs(sum(u)) ** 2 / 3 - 1 / 3) < 1e-13
        assert sign * (gap[1] - r.read(u, pos[2][1, 0])) > 0.00265


def test_simulated_receipt():
    saved = json.loads(r.PATH.read_text())
    actual = r.result()
    for k in (
        "unit",
        "rate_order",
        "wiring",
        "windows",
        "columns",
        "held_left",
        "beta",
    ):
        assert actual[k] == saved[k]
    assert actual["wiring"]["holders"][-1] == 1557806862
    for name, case in actual["readings"].items():
        for key, values in case.items():
            assert np.max(abs(np.array(values) - saved["readings"][name][key])) <= 5
        m = "N" if name == "N" else "P"
        reports = np.array(case["rates"] if m == "P" else [case["write20_F"]]) / r.UNIT
        rows = np.asarray(saved["affine_duration"][m]) / r.UNIT
        predicted = rows[:, 0] + rows[:, 1:] @ reports
        assert max(abs(predicted - np.array(case["means"])[:, 0] / r.UNIT)) < 2e-6
    assert (
        np.max(abs(np.array(saved["gap_plus_beta_F"]) - actual["gap_plus_beta_F"])) <= 5
    )
    for k in ("affine_duration", "all_launch_extrema"):
        for name, values in actual[k].items():
            assert np.max(abs(np.array(values) - saved[k][name])) <= 100
