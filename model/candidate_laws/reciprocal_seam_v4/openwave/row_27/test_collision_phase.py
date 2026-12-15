"""The full six-colour experiment, parity controls and linearized geometry."""

import json
from itertools import permutations

import numpy as np
import pytest

from . import collision_phase as c

DATA = json.loads(c.OUT.read_bytes())


def close(a, b, tol=2e-12):
    np.testing.assert_allclose(a, b, atol=tol, rtol=0)


def test_receipt_and_material_prediction():
    assert c.report() == DATA
    assert c.s.chart() == DATA["chart"]
    for name, records in DATA["arms"].items():
        assert len({min(r["sites"][:2]) for r in records}) == 5
        for r in records:
            for key in ("restored", "live"):
                rates = np.array(r[key]) / c.UNIT
                close(rates.sum(2), 1, 2e-10)
                fx, fy = c.fringes(rates)
                assert abs(fx) > 0.004
                close(fy, 1j * fx, 3e-10)
                close(
                    c.native_odd(rates),
                    r["phase_odd" if key == "restored" else "live_phase_odd"][1]
                    / c.UNIT,
                    1e-9,
                )
        for origin, indices in (("A", (5, 6)), ("B", (7, 0))):
            same, other, own, q, p = np.array(DATA["at_290"][name][origin]) / c.UNIT
            close(
                [other, own],
                [c.native_odd(np.array(records[i]["live"]) / c.UNIT) for i in indices],
                1e-9,
            )
            close([q, p], [1 - 2 * same + 2 * own, other + own - 1 + 2 * same], 3e-10)
    d = DATA["at_290"]
    for origin in ("A", "B"):

        def diff(a, b):
            return (np.array(d[a][origin]) - d[b][origin]) / c.UNIT

        close(diff("outer", "reference")[3:], np.array([1, 1]) / 6144, 2e-10)
        close(diff("difference", "sum"), np.array([0, 0, 1, 2, 1]) * 11 / 292, 2e-10)
    pointer = json.loads(c.pointer.OUT.read_bytes())
    row = next(row for row in pointer["trials"] if row["sites"] == [1, 3])
    close(
        (row["difference"]["total_score"] - row["sum"]["total_score"])
        / pointer["denominator"],
        11 / 146,
        2e-9,
    )


def full(z, i, j, k, restore):
    # Complex pure six-holder input. Keep all three branches of the old
    # colour at i, including correlations with the other three holders.
    axes = [i, j, k] + [m for m in range(6) if m not in (i, j, k)]
    path = c.s.GRID.transpose(axes).ravel()
    initial = z[path].reshape(3, -1)
    result = np.zeros((2, 4, 3))
    origin = c.wall.A if min(i, j) % 2 else c.wall.B
    for basis in c.one_visit.bases():
        for x, y in permutations(basis.T, 2):
            ket = np.column_stack([x, y])
            # Explicit local projections. No compression to three active holders.
            analyzers = [
                ket @ np.array([[1, 1], [t, -t]]) / np.sqrt(2) for t in (1, 1j)
            ]
            for h, v in enumerate((x, y)):
                seed = np.empty((729, 3), complex)
                seed[path] = (v[:, None, None] * initial.T).reshape(729, 3)
                transformed = c.wall.turn(seed, origin)
                if restore:
                    for edge in origin:
                        if edge != min(i, j) and k in (edge, edge + 1):
                            transformed = c.wall.turn(transformed, (edge,) * 3)
                vjk = np.einsum(
                    "i,ijkp->jkp", v.conj(), transformed[path].reshape(3, 3, 3, -1)
                )
                for axis, (lft, rgt) in enumerate(((0, 0), (1, 1), (1, 0), (0, 1))):
                    amp = np.einsum(
                        "ij,kl,ikp->jlp",
                        analyzers[lft].conj(),
                        analyzers[rgt].conj(),
                        vjk,
                    )
                    p = (abs(amp) ** 2).sum(axis=2)
                    neg, pos = p[0, 1] + p[1, 0], np.trace(p)
                    result[h, axis] += np.array([neg, 1 - neg - pos, pos]) / 24
    return result


def test_full_guide_with_spectators_and_an_unresolved_third_colour():
    gen = np.random.default_rng(290)
    z = gen.normal(size=729) + 1j * gen.normal(size=729)
    z /= np.linalg.norm(z)
    rho = np.outer(z, z.conj())
    for i, j, k in c.CONTACTS:
        for restore in (True, False):
            q = c.jr.marginal(rho, (j, k)) if restore else c.live(rho, i, j, k)
            rates = full(z, i, j, k, restore)
            close(rates, c.read(q))
            close(c.native_odd(rates), np.trace((np.eye(9) - c.SWAP) @ q) / 2)
    # Compare against unprobed rotations and local stress, including the
    # imaginary commutators in a moving trial.
    for label, (a, b, outer) in zip(("A", "B"), ((1, 2, 3), (2, 1, 0)), strict=True):

        def odd(vec, edge):
            return np.linalg.norm(vec - vec[c.s.SWAP[edge]]) ** 2 / 4

        before = odd(z, a)
        own = odd(c.wall.turn(z, (a,)), b)
        far = odd(c.wall.turn(z, (outer,)), b)
        assert abs(own - far) > 1e-6
        close(
            np.array(c.pressure(rho)[label]) / c.UNIT,
            [(1 - before) / 2, far, own, before + 2 * own, own + far - before],
            6e-11,
        )


def test_blind_launch_and_reversed_or_shortened_turn():
    rates = c.read(np.eye(9) / 9)
    close(c.native_odd(rates), 1 / 3)
    with pytest.raises(ValueError, match="No phase"):
        c.recover(rates)
    for label, angle in (("reverse", -np.pi / 2), ("short", np.pi / 3), ("idle", 0)):
        pair = DATA["central_controls"][label]
        close(np.array(pair["phase_odd"]) / c.UNIT, [angle, 17 / 73], 6e-11)
    # A phase in just the 22 channel keeps every one-marker column. In
    # fixed axes it multiplies the y fringe alone.
    rho = c.jr.marginal(c.jr.prepare(6), (1, 3))
    d = rho[3, 1]
    assert d > 0.02
    a = (1 - 1j) / 2
    fx, fy = c.fringes(c.read(rho))
    close([fx, fy], [a * d, a.conjugate() * d])
    for b in (1, -1j):
        gate = (np.eye(9) + 1j * c.SWAP) / (1 + 1j)
        gate[4, 4] = b
        one = gate[np.ix_([1, 3], [1, 3])]
        phase = gate[0, 0] * gate[4, 4] / np.linalg.det(one)
        row = np.kron(np.outer(c.ROOT[1], c.ROOT[1]), rho)
        out = np.kron(gate, c.ROOT)
        final = out @ row @ out.conj().T
        close(final[12, 10] / fx, phase)
        close(phase, 1j * b)


def test_phase_is_the_interaction_on_every_binary_word():
    # Independently propagate all subsets by minors. Remove the phase
    # on each doubly occupied active link as a competing prediction.
    from itertools import combinations

    eye = np.eye(6)
    for h, turn in ((1, c.wall.A), (0, c.wall.B)):
        pairs = np.diff(eye, axis=0)[h::2]
        one = eye - (1 + 1j) * pairs.T @ pairs / 2
        for count in range(7):
            subsets = list(combinations(range(6), count))
            ids = [sum(3 ** (5 - i) for i in a) for a in subsets]
            initial = np.eye(729)[:, ids]
            ref = c.wall.turn(initial, turn)[ids]
            free = np.array(
                [
                    [np.linalg.det(one[np.ix_(a, b)]) if count else 1 for b in subsets]
                    for a in subsets
                ]
            )
            phase = np.array(
                [1j ** sum(i in a and i + 1 in a for i in turn) for a in subsets]
            )
            close(ref, free * phase)
            if count == 2:
                assert np.max(abs(ref - free)) > 1.4


def test_folded_geometry_inverse_and_controls():
    g = 1 / np.sqrt(2)
    v = 2 * (1 - g)
    a = g / (2 * v)
    slope = a * np.array([[1.0, -1, 0], [-1, 2, -1], [0, -1, 1]]) - np.eye(3)
    convert = np.array([[2, -3, 1], [-1, 3, -2], [-1, 0, 1]]) / 3
    response = 2 * np.linalg.solve(slope, convert)
    close(response @ np.ones(3), 0)
    assert np.linalg.norm(response, np.inf) < 7.512
    assert np.linalg.norm(response[0], 1) < 4.223
    D = np.diff(np.eye(6), axis=0)
    D = D.T @ D

    def fold(z):
        return (z + z[::-1])[:3] / 2

    def finite(x, drift, alternate, h):
        r = np.exp(h * x)
        lapse = np.sqrt(1 + (g / v) * (D @ r) / r)
        r *= np.sqrt(6 / np.dot(lapse, r**2))
        t = np.exp(h * alternate * np.array([1, -1] * 3))
        area = np.sqrt(g * t) * r**2
        length = lapse / np.sqrt(g * t)
        close(area @ length, 6)
        # Build the hypothesized link interaction from measured field
        # gains and proper space-time volumes, without the inverse.
        coupling = np.exp(h * drift) * (area * length * lapse) / r**4
        phases = np.sqrt(coupling[1:] * coupling[:-1])
        return np.log(area), np.log(phases)

    for x in (*np.eye(6), np.arange(6) / 4, np.ones(6)):
        h = 1e-5
        (u, d), (w, e) = (finite(x, 0.14, -0.23, s * h) for s in (1, -1))
        f = fold((d - e) / (2 * h))
        close(response @ f, fold((u - w) / (2 * h)), 3e-9)
        close((2 * f[0] + f[2]) / 3, 0.14, 2e-9)
    # Odd change invisible at linear order. One end alone can contract.
    x = np.linalg.solve(a * D - np.eye(6), np.array([1, -1] * 3))
    u, d = finite(x, 0, 0, 1e-6)
    w, e = finite(x, 0, 0, -1e-6)
    close((d - e) / 2e-6, 0, 1e-8)
    close((u - w) / 2e-6, 2 * x, 1e-8)
    assert abs(x[0]) > 1


def test_overlapping_triples_and_two_distinct_end_surveys():
    baseline = c.jr.prepare(6)
    outer = dict(c.patches())["outer"]
    for j in (1, 2):
        sites = (j, j + 1, j + 2)
        ref = c.jr.marginal(baseline, sites)
        perturb = (c.jr.marginal(outer, sites) - ref) / c.STEP
        close(c.jr.derivative(ref, perturb, 3), np.log(2) / 18)
        for a, b in ((j, j + 1), (j + 1, j + 2)):
            close(c.jr.marginal(outer, (a, b)), c.jr.marginal(baseline, (a, b)))
    g = 2**-0.5
    a = g / (4 * (1 - g))
    D = np.diff(np.eye(6), axis=0)
    sign = np.array([1, -1] * 3)
    # Five fixed link phases, fixed quartic, no fixed volume assumed.
    # The remaining derivative lies on one line, plus the spring freedom.
    response = a * (D.T @ D) - np.eye(6)
    x = np.linalg.solve(response, sign)
    n = response @ x + x
    close((n - x)[1:] + (n - x)[:-1], 0)
    for motion, turn in ((1, 0), (0, 1), (0.1, 0.5)):
        V = motion * (2 * x + n)
        A = motion * 2 * x + turn * sign / 2
        close(V[1:4].sum() + V[2:5].sum(), 0)
        close(A[1] + A[3] + A[2] + A[4], 0)
        if not motion:
            close(A[1] + A[3], -1)
        else:
            assert abs(V[1:4].sum()) > motion
