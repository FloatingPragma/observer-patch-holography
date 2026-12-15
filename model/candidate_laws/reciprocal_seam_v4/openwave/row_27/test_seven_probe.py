"""Whole-word, return-phase and source-history checks on the seven-holder probe."""

import json

import numpy as np

from . import seven_probe as p

LAYERS = p.flow.registration()[1]
INPUT = np.diag(np.arange(7) != p.C).astype(int)


def full_words(phase, signal=2, source=1):
    # All 3^7 words. 0 is the original letter.
    coords = np.indices((3,) * 7).reshape(7, -1)
    indices = np.arange(3**7).reshape((3,) * 7)
    u = np.zeros((3**7, 7), complex)
    for k in range(7):
        word = np.zeros(7, dtype=int)
        word[p.C] = signal
        word[k] = source
        u[indices[tuple(word)], k] = 1
    count = 0
    results = []
    appointments = {7: 4, 9: 1, 11: 4, 13: 1}
    for t, layer in enumerate(["CD BF", "DE AB", "DG", "BC"] * 2, 6):
        for e in layer.split():
            a, b = map("ABCDEFG".index, e)
            u = u + 1j * u[indices.swapaxes(a, b).ravel()]
            count += 1
        if t in appointments:
            yes = coords[appointments[t]] == signal
            results.append(u[yes].conj().T @ u[yes] / 2**count)
            u[yes] = 0
        if t == 9:
            u[coords[2] == signal] *= phase
    return np.stack([*results, u.conj().T @ u / 2**count])


def test_operator_and_phase():
    for phase in (1, 1j, -1, -1j):
        outcomes = p.effects(LAYERS, phase)
        np.testing.assert_array_equal(outcomes, full_words(phase))
        np.testing.assert_array_equal(outcomes, full_words(phase, signal=1, source=2))
        np.testing.assert_array_equal(outcomes.sum(axis=0), np.eye(7))
        np.testing.assert_array_equal(outcomes[:2], [INPUT / 4] * 2)
        np.testing.assert_array_equal(outcomes[2:4].sum(axis=0), 3 * INPUT / 16)
    average = (p.effects(LAYERS) + p.effects(LAYERS, -1)) / 2
    np.testing.assert_array_equal(average[2:4], [3 * INPUT / 32] * 2)
    # At 9, no previous report. Compute the path overlap independently.
    branches, n = p.stop(LAYERS, 9, monitor=True)
    w = branches[0]
    perm = np.array([0, 1, 3, 2, 4, 5, 6])
    j, k = w[p.TAG == p.C], w[7 * perm[p.I2] + perm[p.I3]][p.TAG == p.C]
    np.testing.assert_array_equal(j.conj().T @ j / n, INPUT / 4)
    np.testing.assert_array_equal(k.conj().T @ k / n, INPUT / 8)
    z = j.conj().T @ k / n
    for phase in (1, 1j, -1, -1j):
        y = phase.conjugate() * z
        events = p.effects(LAYERS, phase)
        np.testing.assert_array_equal((y - y.conj().T) / (2j), events[2] - events[3])


def test_same_history_and_threshold():
    saved = json.loads(p.OUT.read_text())
    assert p.receipt() == saved
    r = saved["source_by_write"]
    a, m, t = (np.array(r[k]) for k in ("original", "tag_and_receivers", "tag"))
    for q in (a, m, t):
        assert not q[:, 2].any()
        np.testing.assert_array_equal(q[:10], a[:10])
    assert not a[:7, 1].any()
    np.testing.assert_array_equal(a[:10, 0], np.full((10, 7), p.SCALE))
    np.testing.assert_array_equal(
        2 * a[7, 1], p.SCALE * np.array([0, 0, 0, 1, -1, 0, 0])
    )
    assert (a[10, 0] != t[10, 0]).any()
    # All 21 untwisted odd rates at five compare equal, including the links
    # through C on the pre-tag copies.
    for i in range(7):
        for j in range(i):
            v = np.eye(7)[i] - np.eye(7)[j]
            np.testing.assert_array_equal(v @ p.CARDS @ v, [2, 0, 0])
    # Check that the example arms are precisely the earlier history pair.
    earlier = dict(p.flow.targets(LAYERS))
    for sign, suffix in [(1, "plus"), (-1, "minus")]:
        np.testing.assert_array_equal(
            (np.eye(7) + sign * p.H / 2) / 7, earlier["history_" + suffix]
        )


def test_velocity_and_first_records():
    data = p.receipt()
    M = np.array([data["phase_quarter_turns"][str(k)] for k in range(4)]) / p.SCALE
    h = np.array([2, 1, 0]) @ M / 14
    r = np.array([2, -1, 0]) @ M / 14
    np.testing.assert_array_equal(np.rint(h[0] * 224), [48, 48, 26, 10, 92])
    np.testing.assert_array_equal(np.rint(r[0] * 224), [48, 48, 28, 8, 92])
    np.testing.assert_allclose(h[2] - r[2], r[0] - h[0], rtol=0, atol=1e-15)
    contrast = (h[0, :4] - r[0, :4]) * 56 / 33
    np.testing.assert_allclose(contrast @ [2, 4, 6, 8], 1 / 33, rtol=0, atol=1e-15)
    np.testing.assert_allclose(contrast @ [0, 1, 0, 1], 1 / 66, rtol=0, atol=1e-15)
    np.testing.assert_allclose(contrast @ [0, 0, 1, 1], 0, rtol=0, atol=1e-15)
    # lambda and nu in the two measured quadratures. No common phase fit.
    W = M[:, :, 2] - M[:, :, 3]
    np.testing.assert_array_equal(W[:2] * 32, [[18, -4, -1], [-12, 2, 1]])
    for s in (-1, 1):
        # Positive by strict diagonal dominance.
        R = 20 * np.eye(7) + s * (p.H - 4 * p.N)
        assert max(abs(R - 20 * np.eye(7)).sum(1)) < 20
        np.testing.assert_array_equal(np.array([20, s, -4 * s]) @ M[0], 20 * M[0, 0])
        assert not np.array_equal(np.array([20, s, -4 * s]) @ M[1], 20 * M[1, 0])


def every_report(phase=1, phases=None):
    # Keep later questions after an earlier yes, with no feedback. A pulse
    # pattern is specified by one phase per possible tag position per stop.
    states = {"": p.launch()}
    norm = 1
    for t in range(6, 14):
        for pair in LAYERS[(t - 1) % 4]:
            states = {k: p.turn(v, pair) for k, v in states.items()}
            norm *= 2
        if t in p.QUESTIONS:
            hit = p.TAG == p.QUESTIONS[t]
            states = {
                k + str(flag): v * (hit[:, None] == flag)
                for k, v in states.items()
                for flag in [0, 1]
            }
        if phases is None:
            if t == 9:
                for v in states.values():
                    v[p.TAG == p.C] *= phase
        else:
            for v in states.values():
                v *= np.append(phases[t - 6], 1)[p.TAG, None]
    return {k: v.conj().T @ v / norm for k, v in states.items()}


def test_extra_answers_do_not_fix_history():
    twin = (
        sum(p.oriented(a) for a in ("AE", "AG", "EF"))
        - p.oriented("BD")
        - p.oriented("BG")
    )
    # Positivity. Twice I plus or minus the directed path is a sum of
    # two-site positive matrices and a diagonal remainder.
    assert max(np.abs(twin).sum(1)) == 2
    for t in range(9):
        for tag in [False, True]:
            states, n = p.stop(LAYERS, t, tag=tag, monitor=tag)
            r = sum(
                np.einsum("ij,jk,ik->i", w, twin, w.conj()) for w in states.values()
            )
            np.testing.assert_array_equal(r.reshape(7, 7).sum(1), np.zeros(7))
    for phase in (1, -1, 1j, -1j):
        full = every_report(phase)
        e, b, q, r, miss = p.effects(LAYERS, phase)
        allowed = {
            "1000": e / 2,
            "1010": e / 2,
            "0100": 7 * b / 8,
            "0101": b / 8,
            "0010": q,
            "0001": r,
            "0000": miss,
        }
        for word, effect in full.items():
            np.testing.assert_array_equal(effect, allowed.get(word, np.zeros_like(e)))
            assert np.trace(effect @ (twin - p.H)) == 0
    for seed in range(3):
        phases = (1j) ** np.random.default_rng(seed).integers(0, 4, (8, 7))
        for effect in every_report(phases=phases).values():
            assert np.trace(effect @ (twin - p.H)) == 0


def test_steady_calibration_and_back_reaction():
    sweep = p.flow.propagator(LAYERS, 5, 9)
    basis = [np.eye(7)]
    for j in (1, 2, 3):
        w = np.linalg.matrix_power(sweep, j)
        basis.extend([(w + w.conj().T) / 2, (w - w.conj().T) / (2j)])
    cards = np.array(
        [[-12, -16, -26, 8, -16, 16, 0], [504, -58, 812, -544, -40, 96, -208]]
    ) @ np.array(basis).reshape(7, 49)
    cards = cards.reshape(2, 7, 7)
    assert np.max(abs(cards).sum(axis=2)) < 16
    np.testing.assert_array_equal(sweep @ cards @ sweep.conj().T, cards)
    for t in range(5, 9):
        u = p.flow.propagator(LAYERS, 5, t)
        m = u @ cards @ u.conj().T
        np.testing.assert_array_equal(m.diagonal(axis1=1, axis2=2), np.zeros((2, 7)))
        for pair in LAYERS[t % 4]:
            i, j = map(p.NAMES.index, pair)
            np.testing.assert_array_equal(m[:, i, j].real, [0, 0])
    np.testing.assert_array_equal(-m[:, p.C, p.D].real, [1, 0])
    np.testing.assert_array_equal(-m[:, p.B, p.F].real, [0, 1])
    for q, expected in [(1, [-7, 1]), (1j, [-4, 2])]:
        a = p.effects(LAYERS, q)
        response = 16 * np.einsum("ij,tji->t", a[2] - a[3], cards)
        np.testing.assert_array_equal(response, expected)
    states, n = p.stop(LAYERS, 8, monitor=True)
    source = (
        sum(np.einsum("ij,tjk,ik->ti", w, cards, w.conj()) for w in states.values()) / n
    )
    np.testing.assert_array_equal(2 * source.reshape(2, 7, 7).sum(2)[:, p.D], [1, -1])


def test_weak_emission():
    for amplitude in (0.125, 0.5, 1):
        # Probe on the blank colour only. Keep both the no-tag and
        # one-tag sectors, including coherences within the no-tag sector.
        initial = np.diag(np.sqrt(1 - amplitude**2 * INPUT.diagonal()))
        u = p.launch(tag=False) @ initial + amplitude * p.launch() @ INPUT
        np.testing.assert_allclose(u.conj().T @ u, np.eye(7), atol=1e-15, rtol=0)
        norm = 1
        hits = []
        for t in range(6, 14):
            for pair in LAYERS[(t - 1) % 4]:
                u = p.turn(u, pair)
                norm *= 2
            if t in p.QUESTIONS:
                hit = p.TAG == p.QUESTIONS[t]
                hits.append(u[hit].conj().T @ u[hit] / norm)
                u[hit] = 0
        np.testing.assert_array_equal(hits, amplitude**2 * p.effects(LAYERS)[:4])
