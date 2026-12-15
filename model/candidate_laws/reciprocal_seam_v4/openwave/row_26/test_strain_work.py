"""Check ordered shifts, their independently priced receiver and braid calibration."""

import json

import numpy as np

from . import strain_work as r
from . import test_pair_pressure as g


def close(x, y):
    np.testing.assert_allclose(x, y, atol=3e-13, rtol=0)


def test_readings_and_held_fractional_turn():
    data = json.loads(r.OUT.read_bytes())
    assert data == r.report()
    ref = json.loads(r.relay.OUT.read_bytes())
    for name, trials in data["trials"].items():
        for j, pair in enumerate(trials):
            slopes = []
            for z in pair:
                slope, held = r.infer(z)
                close(held, np.asarray(z[2]) / r.UNIT)
                slopes.append(slope)
            base = ref["trials"][name]["routes"][j]
            close(slopes[0], base["excess"] / ref["denominator"])
            close(np.mean(slopes), base["pressure"] / ref["denominator"])
            if name == "minus" and not j:
                close(slopes, [1, 0])
    for label, hold in [("dephased", 11 / 300), ("outer", 7 / 120)]:
        # Same loss at one whole displacement. Different at a half.
        for z in data["trials"][label][0]:
            close(4 * np.array([z[0][1], z[2][1]]) / r.UNIT - 1, [0, hold])


def test_exact_full_operator_and_common_order_weight():
    # Reconstruct both numbers from controlled native turns and compare
    # their equally weighted mean with the independent momentum flux.
    eye = g.IDENTITY
    for (a, b, c), parity in zip(r.ORIGINS, (1, 0), strict=True):
        other = g.T[4] if not parity else eye
        base = g.A if parity else g.B
        face = g.scores(parity)[3]
        want = (face[2] + face[3]) / 2
        results = []
        for order in ((a, b, c), (c, b, a)):
            arms = []
            for whole in (False, True):
                u = other
                for k in order:
                    if k == c:
                        turn = g.T[c]
                    elif whole:
                        turn = eye - 2 * g.P[k]
                    else:
                        turn = eye if k == a else g.T[b]
                    u = turn @ u
                arms.append(g.adj(base) @ u)
            end, swap = arms
            score = 1j * (end - eye + (eye - swap) / (1 + 1j))
            direct = 2 * g.adj(g.T[order[0]]) @ g.P[b] @ g.T[order[0]] - g.P[a]
            assert not (score - direct).count_nonzero()
            results.append(score)
        assert not (sum(results) - 2 * want).count_nonzero()
        assert (results[0] - results[1]).count_nonzero()


def test_braid_with_supplied_offsets_and_integer_duration_failure():
    eye = np.eye(27)
    grid = np.arange(27).reshape(3, 3, 3)
    a, b = [eye[grid.swapaxes(i, i + 1).ravel()] for i in (0, 1)]

    def numerator(s, x):
        return eye + 1j * x * s

    for x, y, z in ((1, 1, 2), (0.5, 0.5, 1), (1, 0.5, 1), (-1, 2, 1)):
        u = numerator(a, x) @ numerator(b, z) @ numerator(a, y)
        v = numerator(b, y) @ numerator(a, z) @ numerator(b, x)
        assert np.array_equal(u - v, 1j * (x + y - z) * (a - b))
    ta, tb = numerator(a, 1) / (1 + 1j), numerator(b, 1) / (1 + 1j)
    # Marker 211. With ordinary doubled duration the middle gate is a full swap.
    close([abs((ta @ b @ ta)[9, 9]) ** 2, abs((tb @ a @ tb)[9, 9]) ** 2], [1 / 4, 0])
    middle = numerator(b, 2) / (1 + 2j)
    close(abs((ta @ middle @ ta)[9, 9]) ** 2, 1 / 5)


def test_changed_law():
    # Use 291 and 483 sharp launches to distinguish a change in the ratio
    # of odd amplitudes, even with a floating overall pressure gain.
    z = np.eye(729)[:, [81, 3]]

    def turn(z, j, t):
        return (z + 1j * t * z[r.W.s.SWAP[j]]) / (1 + 1j * t)

    def outputs(kappa, s):
        a, b, c = r.ORIGINS[0]
        paths = []
        for route in ((a, b, c), (c, b, a)):
            w = z
            for j in route:
                w = turn(w, j, kappa * {a: 1 - s, b: s, c: 1}[j])
            paths.append(w)
        return np.array(paths)

    def pressure(k):
        def p(z, j):
            return (abs(z - z[r.W.s.SWAP[j]]) ** 2).sum(0) / 4

        return p(turn(z, 1, k), 2) + p(turn(z, 3, k), 2) - p(z, 1)

    def measured(k, s):
        left, right = outputs(k, 0), outputs(k, s)
        return -(left.conj() * right).sum(axis=1).imag.mean(axis=0)

    h = 1e-5
    for k, expect in ((1, [-0.25, 0.25]), (0.5, [-0.35, 0.05])):
        got = (measured(k, h) - measured(k, -h)) / (2 * h)
        np.testing.assert_allclose(got, expect, atol=3e-10, rtol=0)
        if k == 1:
            close(pressure(k), expect)
        else:
            close(pressure(k), [-0.4, 0.1])


def test_restored_price_and_missing_controller_work():
    positions = 3 ** np.arange(5, -1, -1)

    def restrict(m):
        return m[positions][:, positions].toarray()

    h = restrict(sum(g.P[k] for k in r.W.B))
    q = restrict(sum(g.scores(0)[0]))
    f = restrict(g.A @ g.B)
    close(q, 2 * np.eye(6) - (1 - 1j) * f - (1 + 1j) * f.conj().T)
    for name, z in r.relay.launches():
        if name not in ("dephased", "outer", "middle", "inner", "even_inner"):
            continue
        x = z[positions]
        rho = x @ x.conj().T
        close(np.trace(rho), 1)
        close(h @ rho, rho @ h)
        close(q @ rho, rho @ q)
        for order in (False, True):

            def arm(s):
                return r.shift(z, r.ORIGINS[0], order, s)[positions]

            base = arm(0)
            close(base @ base.conj().T, rho)
            w = arm(0.5)
            # Trace out the two orientations. Adding an unread record of
            # orientation preserves this marginal and removes the X fringe.
            coherent = np.stack([base, 1j * w]) / np.sqrt(2)
            marked = np.zeros((2, 2, *base.shape), complex)
            marked[0, 0], marked[1, 1] = coherent
            guide = np.einsum("ark,ask->rs", coherent, coherent.conj())
            close(guide, np.einsum("abrk,absk->rs", marked, marked.conj()))
            close(np.vdot(marked[0], marked[1]), 0)
            if name == "dephased":
                close(guide, rho)
                close(2 * np.vdot(coherent[0], coherent[1]).real, 11 / 300)
            step = 1e-5
            for price in (h, q):
                plus = arm(step)
                minus = arm(-step)
                slope = (
                    np.vdot(plus, price @ plus) - np.vdot(minus, price @ minus)
                ) / (2 * step)
                assert abs(slope) < 2e-9
