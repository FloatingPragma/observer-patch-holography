"""Direct terminal signs and an independent interval replay of the five layers."""

from itertools import combinations
import json

from flint import acb, acb_mat, arb, arb_mat, ctx
import numpy as np

from . import guide_clock as g


def test_held_stop_and_controls():
    fresh = g.report()
    saved = json.loads(g.OUT.read_bytes())

    def compare(a, b):
        if isinstance(a, dict):
            assert a.keys() == b.keys()
            for key in a:
                compare(a[key], b[key])
        elif isinstance(a, list):
            for x, y in zip(a, b, strict=True):
                compare(x, y)
        elif isinstance(a, float):
            assert abs(a - b) < 2e-11
        else:
            assert a == b

    compare(fresh, saved)
    k = {(i, j): x + 1j * y for i, j, x, y in saved["panel_i_j_X_Y"]}
    gains = (1 + np.arange(11)) * np.exp(1j * np.arange(11) ** 2)
    held = {ij: z * gains[ij[0]].conjugate() * gains[ij[1]] for ij, z in k.items()}
    pulse = g.triangle(held, 3, 9)
    stop = min(range(1, 9), key=lambda i: abs(g.triangle(k, i, 9) - pulse))
    assert stop == 3
    for j in range(2, 11):
        assert abs(g.triangle(held, 1, j) - 1) < 1e-10
    ref = fresh["third_sweep"]
    direct, marked = np.array(ref["free_marked_hits"]) / ref["trials_each"]
    pred = fresh["J_at_sweeps_1_through_10"][stop - 1]
    assert abs(direct - pred) < ref["simultaneous_error"] < 0.00117
    assert abs(marked - ref["marked_prediction"]) < ref["simultaneous_error"]
    assert abs(marked - pred) > 0.098

    # A genuine point-clock example with arbitrary endpoint gains passes.
    good = {(i, j): -gains[i].conjugate() * gains[j] / (j**2 - i**2) ** 2 for i, j in k}
    assert abs(g.triangle(good, 3, 9) + 1) < 1e-12
    assert abs(np.diff(g.optical(good))[0]) < 1e-12
    d, r = g.optical(held)
    assert 1.4 * d < 0.6 * r


def test_two_terminal_colour_bases():
    def propagate(tag, t, state):
        sector, order = g.rail_tag.guide(tag)
        return sector.evolve(5 * t, state[np.argsort(order)])[order]

    for i, j in [(3, 6), (3, 9)]:
        a = propagate(1, j, np.eye(11)[0])
        b = propagate(2, j - i, g.CUT * propagate(2, i, np.eye(11)[0]))
        # X+ and Y+ at each home. The second sign reversal is classical.
        signs = []
        for phase in (1, -1j):
            pos, neg = [abs(a + sign * phase * b) ** 2 / 4 for sign in (1, -1)]
            assert abs(sum(pos + neg) - 1) < 1e-12
            signs.append(g.CUT @ (pos - neg))
        assert abs(complex(*signs) - g.CUT @ g.form(g.sweeps(), i, j) @ g.CUT) < 1e-12


def test_interval_witness_and_phase_separation():
    with ctx.workprec(144):
        names = "GABCDEHJKLF"
        sites = range(len(names))
        identity = acb_mat([[int(i == j) for j in sites] for i in sites])
        sweep = identity
        for matching in ("AJ DL BC", "GA BK CD", "AB DE", "EH", "EF"):
            h = acb_mat(11, 11)
            for i, d in enumerate([0, 1, 2, 3, 4, 5, 6, 2, 3, 5, 6]):
                h[i, i] = arb(d) / 108
            for edge in matching.split():
                i, j = map(names.index, edge)
                h[i, i] += arb.pi() / 4
                h[j, j] += arb.pi() / 4
                h[i, j] = h[j, i] = -arb.pi() / 4
            sweep = (acb(0, -1) * h).exp() * sweep
        v = [identity]
        for _ in range(10):
            v.append(sweep * v[-1])

        def entry(i, j, a, b):
            return v[j][a, 0].conjugate() * v[j - i][a, b] * v[i][b, 0]

        weights = dict(zip(combinations(g.DATES, 2), g.WEIGHTS, strict=True))
        assert sum(map(abs, weights.values())) == 417
        m = arb_mat(10, 10)
        for a in range(1, 11):
            for b in range(1, 11):
                m[a - 1, b - 1] = sum(
                    w * (entry(i, j, a, b) + entry(i, j, b, a)).imag / 2
                    for (i, j), w in weights.items()
                )
            m[a - 1, a - 1] -= arb(17) / 1000
            assert arb_mat([r[:a] for r in m.tolist()[:a]]).det() > 0

        f = [1 if x in "GABJK" else -1 for x in names]
        k = {
            (i, j): sum(f[a] * f[b] * entry(i, j, a, b) for a in sites for b in sites)
            for i, j in combinations(sites, 2)
        }
        for i, j, x, y in json.loads(g.OUT.read_bytes())["panel_i_j_X_Y"]:
            assert abs(k[i, j] - acb(x, y)) < arb("1e-11")
            assert abs(k[i, j]) > arb(".0638")
            if i == 0:
                assert k[i, j].real > 0
        for pairs, gap in [
            ([(i, 9) for i in range(1, 9)], ".00629"),
            (combinations(range(2, 11), 2), ".000110"),
        ]:
            phases = [k[p] / abs(k[p]) for p in pairs]
            assert all(abs(x - y) > arb(gap) for x, y in combinations(phases, 2))
