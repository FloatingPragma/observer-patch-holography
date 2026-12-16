"""Independent Q calibration, terminal instruments and all reduced matrix units."""

import json
from math import cos, log, pi, sin

import numpy as np
import pytest
from scipy.linalg import expm

from . import q_edge as q


def close(a, b):
    np.testing.assert_allclose(a, b, atol=3e-14, rtol=0)


@pytest.fixture(scope="module")
def panel():
    p, h, s, ids = q.qr.apparatus()
    return s, ids, q.detector(p, h, s)


def test_replay(panel):
    s, ids, det = panel
    assert len(s.words) == 6
    close(det[:, ids], np.eye(5)[[0, 1, 2, 0]].T)
    close(det.sum(axis=1), [2, 1, 1, 1, 1])
    saved = json.loads(q.OUT.read_bytes())
    seen = q.report()
    assert (
        seen["manifest"]
        == saved["manifest"]
        == "4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47"
    )
    assert seen["Q"] == saved["Q"] == [1597177412, 1597177456]
    assert seen["ninths"] == saved["ninths"] == [0, 2, -2, 4, -4]
    close(seen["stay"], saved["stay"])
    assert len(seen["records"]) == len(saved["records"]) == 6
    for name, row in seen["records"].items():
        ref = saved["records"][name]
        for k in ("theta_in_twelfths", "phase"):
            assert row[k] == ref[k]
        for k in ("AC", "AD", *q.MARKS):
            assert row[k].keys() == ref[k].keys()
            for item in row[k]:
                close(row[k][item], ref[k][item])


def test_equivalent_charge_and_pulse_codes(panel):
    s, ids, _ = panel
    e = np.array(s.fluxes)[ids]
    close(e[:, 0], 1)
    for labels, sign in [(q.X, 1), (q.Y, -1)]:
        close(-(e[:, 1] + sign * e[:, 2]) / 4, labels)
        light = q.code(labels)
        close(light.T @ light, np.eye(3))
        launch = np.eye(6)[[ids[0], ids[-1]]]
        bare = np.stack([s.evolve(2, x)[ids] for x in launch], axis=1)
        pulse = np.exp(-1j * pi * (e[:, 1] + sign * e[:, 2]) / 8)
        span = np.column_stack((bare, pulse[:, None] * bare))
        assert np.linalg.matrix_rank(span, tol=1e-12) == 3
        close(light @ light.T @ span, span)
    opposite = q.code(q.X).T @ q.code(q.Y)
    close(np.linalg.svd(opposite, compute_uv=False), [1, 1, 0])
    assert np.linalg.matrix_rank(np.column_stack([q.code(q.X), q.code(q.Y)])) == 4


def test_complementary_reading_on_every_logical_matrix_unit():
    for team, labels in (("AC", q.X), ("AD", q.Y)):
        maps = q.sides(team)
        close(maps.sum(axis=(0, 1)), 1)
        close(maps.sum(axis=(0, 2)), 1)
        for i, w in enumerate(q.qr.NAMES):
            assert len(set(team) & set(w)) - 1 == labels[i]
        images = np.einsum("ik,ijl->kjl", q.code(labels), maps)
        for k, a in enumerate(images):
            for j, b in enumerate(images):
                for m in [a @ b.T, a.T @ b]:
                    if j != k:
                        close(m, 0)
                    else:
                        close(
                            np.linalg.eigvalsh(m),
                            [0, 0, 0.5, 0.5] if k == 1 else [0, 0, 0, 1],
                        )
                        close(m, np.diag(np.diag(m)))


def test_real_and_imaginary_launch_and_mark_controls(panel):
    s, ids, det = panel
    step, outer, _, _ = q.controls(s, ids)
    for theta in (-pi / 4, -pi / 12, 0, pi / 12, pi / 4):
        for phase in (1, 1j, np.exp(0.37j)):
            a, b = cos(theta), phase * sin(theta)
            x = s.launch() * a
            x[ids[-1]] = b
            amplitudes = s.evolve(2, x)[ids]
            ideal = np.array([a - b, 1j * (a + b), 1j * (a + b), b - a]) / 2
            close(
                np.outer(amplitudes, amplitudes.conj()), np.outer(ideal, ideal.conj())
            )
            p = abs(a + b) ** 2 / 2
            first = q.balance(amplitudes, "AC", q.X)
            second = q.balance(amplitudes, "AD", q.Y)
            for d, r in ((first, p), (second, 1 - p)):
                close(d["edge"], (1 - r) * log(2))
                close(d["trit"] + d["edge"], d["side"])
                close(d["side"], q.entropy([p, 1 - p]) + log(2))
            for mark, w in zip(q.MARKS, (0, 0, p / 2, (1 - p) / 2, 0.5), strict=True):
                rho = q.trial(amplitudes, mark)
                close(1 - q.read(outer, det, rho)[0], w)
                rates = q.read(step, det, rho)
                close(q.witness(rates, *q.controls(s, ids)[2:])["active"], p)
                if mark == "none":
                    close(rates, det @ (abs(s.evolve(4, x)) ** 2))


def test_isolated_visit_exact_on_six_words(panel):
    s, ids, det = panel
    outer = expm(-1j * s._generator((1, 2)))
    # Reconstruct the resonant contacts on the four crossing orders.
    a, b = [np.eye(6)[swap] for swap in s.swaps[1:]]
    product = (np.eye(6) + 1j * a) @ (np.eye(6) + 1j * b) / 2
    close(outer[:, ids], -1j * np.exp(-9j / 108) * product[:, ids])
    desired = np.zeros((6, 2))
    desired[ids, :] = np.array([[1, 0], [0, 1], [0, 1], [-1, 0]]) / np.sqrt(2)
    close(outer.conj().T @ np.diag(det[0]) @ outer, desired @ desired.T)


def test_grouping_is_needed_off_the_release_plane(panel):
    s, ids, det = panel
    step = q.controls(s, ids)[0]
    x = np.array([1, 1, 0, 0]) / np.sqrt(2)
    rates = [q.read(step, det, q.trial(x, m)) for m in ("none", "pair")]
    a, b = rates
    close(a[[0, 3, 4]], b[[0, 3, 4]])
    close(a[1] + a[2], b[1] + b[2])
    assert b[1] - a[1] > 0.12


def test_inverse_on_complete_hermitian_basis(panel):
    s, ids, det = panel
    step, _, u, v = q.controls(s, ids)

    def stay(d):
        w = np.hypot(pi / 4, d)
        # Relative to the AD stay. The active exchange pays its own scalar phase.
        return np.exp(-1j * (d + pi / 4)) * (cos(w) + 1j * d * sin(w) / w)

    close([u, v], [stay(4 / 108), stay(12 / 108)])
    e = np.eye(4)
    rays = list(e)
    rays.extend(
        (e[i] + t * e[j]) / np.sqrt(2)
        for j in range(4)
        for i in range(j)
        for t in (1, 1j)
    )
    assert len(rays) == 16
    for x in rays:
        r = q.read(step, det, q.trial(x, "none"))
        a, b, c, d = x
        close(r[0], (abs(a - d) ** 2 + abs(u * b + v * c) ** 2) / 2)
        gap = q.witness(r, u, v)
        close(gap["active"], abs(b) ** 2 + abs(c) ** 2)
        target = (
            abs(a + d) ** 2 / 2
            + abs(u * v) * abs(u / abs(u) * b - v / abs(v) * c) ** 2 / 2
        )
        close(gap["deficit"], target)
        assert (abs(a + d) ** 2 + abs(b - c) ** 2) / 2 <= gap[
            "wrong_pair_upper"
        ] + 1e-13
        assert 1 < gap["tv_gain"] < 1.001


def test_one_histogram_witness_and_rejected_calibrations(panel):
    s, ids, det = panel
    step, _, u, v = q.controls(s, ids)
    x = s.evolve(2)[ids]
    seen = q.witness(q.read(step, det, q.trial(x, "none")), u, v)
    assert 0.000202 < seen["wrong_pair_upper"] < 0.000203
    control = q.witness(q.read(step, det, q.trial(x, "word")), u, v)
    assert control["deficit"] > 0.375
    for r in ([0.5, 0.5, 0], [0.5, 0, 0, 0, 0], [-0.1, 1, 0.1, 0, 0]):
        with pytest.raises(ValueError):
            q.witness(r, u, v)
    for bad in (0, 1):
        with pytest.raises(ValueError):
            q.witness([1, 0, 0, 0, 0], bad, v)
