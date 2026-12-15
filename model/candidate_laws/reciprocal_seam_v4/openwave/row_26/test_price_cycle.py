"""Native switching and the independently reconstructed pressure at 290."""

from itertools import combinations_with_replacement, pairwise
import json
import numpy as np

from . import price_cycle as p, test_pair_pressure as faces

DATA = json.loads(p.OUT.read_bytes())
ROWS = DATA["stops"]


def test_repeat_receipt_and_live_fringe():
    assert p.report() == DATA
    for name, q in p.probes():
        row = ROWS[name]
        # A different detector. Each selected sender is replaced by a fresh
        # launch, with joint phase comparisons on the remaining pair.
        observed = p.rim.collision.pressure(q)["A"][-1] / p.rim.collision.UNIT
        for live in (False, True):
            assert abs(p.pressure(row, live) - observed) < 8e-11


def test_operator_equality_for_both_schedules():
    # Dyadic sparse arithmetic through the whole six-qutrit space.
    def pull(u, x):
        return faces.adj(u) @ x @ u

    a, b, c = faces.P[1:4]
    t = faces.T[2]
    for j in (1, 3):
        x = faces.P[j]
        turn = faces.T[j]
        assert not (
            pull(t, x) - turn @ b @ faces.adj(turn) - (x - b) / 2
        ).count_nonzero()
    s = sum(faces.scores(1)[3][2:4]) / 2
    u = faces.A
    pb = pull(u, b)
    h = a + c
    d = faces.P[0] + faces.P[4]
    full = faces.B @ u
    w4 = pull(t @ u, h) - h
    w6 = pull(full, h) - h
    assert not (s - w4 - pb - (c - a) / 2).count_nonzero()
    assert not (
        s - w6 / 2 - pb - pull(u @ full, d) + pull(u, d) / 2 + a
    ).count_nonzero()
    assert (w4 - w6).count_nonzero()


def test_actual_active_generators_on_all_middle_sectors():
    # Use the registered solver in its own inventory basis. Include all
    # electric phases. Tracing out the endpoints follows from locality.
    chart = DATA["chart"]
    ids = [chart["holders"][i] for i in p.CORE]
    order = np.argsort(chart["priorities"][1:4])
    edges = list(pairwise(ids))
    flux = chart["field"][1:4]
    u = np.zeros((81, 81), complex)
    h = np.zeros((81, 81))
    for stocks in combinations_with_replacement((1, 2, 3), 4):
        s = p.Sector(
            [edges[i] for i in order],
            dict(zip(ids, stocks, strict=True)),
            [flux[i] for i in order],
        )
        assert s.layers == ((0, 1), (2,))
        idx = [
            sum(
                (word[s.owners.index(holder)] - 1) * 3 ** (3 - i)
                for i, holder in enumerate(ids)
            )
            for word in s.words
        ]
        u[np.ix_(idx, idx)] = np.column_stack(
            [s.evolve(2, v) for v in np.eye(len(idx))]
        )
        h[np.ix_(idx, idx)] = s._generator(s.layers[0])
    np.testing.assert_allclose(u.conj().T @ u, np.eye(81), atol=3e-15)
    eye = np.eye(81)
    word = np.arange(81).reshape((3,) * 4)
    expected = 29 / 108 * eye
    for j in (0, 2):
        expected += np.pi / 4 * (eye - eye[word.swapaxes(j, j + 1).ravel()])
    np.testing.assert_allclose(h, expected, rtol=0, atol=5e-16)
    for name, q in p.probes():
        rho = p.jr.marginal(q, p.CORE)
        result = np.trace(h @ (u @ rho @ u.conj().T - rho))
        assert abs(result - p.work(ROWS[name]) * np.pi / 2) < 2e-11


def test_local_calibrations_and_rate_alias():
    for record in DATA["calibrations"]:
        rows = record["rows"]
        fit = p.turn_scale.infer(rows)
        lo, hi = fit["g"]
        assert 0.78539814 < lo < np.pi / 4 < hi < 0.78539818
        assert fit["chi"][0] < 1 / 108 < fit["chi"][1]
        h1, h2 = (p.turn_scale.h(r, 8) for r in fit["ratio"])
        assert hi * h2 < np.pi / 2
        _, flip, sign = np.array(rows["8"]) / p.UNIT
        assert (np.sin(lo * h1) / h2) ** 2 < flip < (np.sin(hi * h2) / h1) ** 2
        assert 8 * fit["ratio"][0] * flip < sign < 8 * fit["ratio"][1] * flip
        # Same equal-colour gate and price ratio. Five times the price.
        ratio = 1 / (27 * np.pi)
        g = 5 * np.pi / 4
        assert abs(np.exp(-2j * g) + 1j) < 1e-14
        fold = p.turn_scale.h(ratio, 5)
        assert abs((np.sin(g * fold) / fold) ** 2 - rows["5"][1] / p.UNIT) > 1e-3


def test_shared_pointer_rim_motion_and_walls():
    total = ROWS["sum"]
    diff = ROWS["difference"]
    assert abs(p.work(diff) - p.work(total) - 71 / 2920) < 2e-11
    assert abs(p.work(diff, "six_live") - p.work(total, "six_live") - 39 / 5840) < 2e-11
    assert abs((p.pressure(diff) - p.pressure(total)) / 6 - 11 / 1752) < 4e-12
    mix = p.pointer.pointer(p.jr.prepare(6), p.wall.WORDS, (1, 3), -1, False)[1]
    assert p.record(mix) == ROWS["mixture"]
    for sign, name in [(1, "increase"), (-1, "decrease")]:
        for early in (True, False):
            row = ROWS[name + ("_early" if early else "")]
            assert abs(p.work(row) - (1 if early else -1) * sign / 36) < 1e-11
            assert abs(p.pressure(row) - 17 / 73 - sign / 36) < 1e-11
    for name, reading in [("moving+", 0), ("moving-", 0.5)]:
        assert abs(p.work(ROWS[name])) < 1e-11
        assert abs(p.pressure(ROWS[name]) - reading) < 1e-11
