"""Direct layout, cut and timing checks for the repeated opening."""

from functools import cache
from itertools import permutations, product
import json

import numpy as np
from scipy.linalg import expm

from . import wider_gaps as w


def histories(start, visits, slots):
    # Can any branch passing through each report include a closed gap?
    paths = {frozenset(start): False}
    for n in visits:
        for k in np.where(slots == 1 + (n - 1) % 7)[0].tolist():
            if k < 437:
                continue
            edge = {k, k + 1}
            nxt = paths.copy()
            for p, bad in paths.items():
                if len(p & edge) == 1:
                    y = p ^ edge
                    s = sorted(y)
                    nxt[y] = (
                        nxt.get(y, False)
                        or bad
                        or any(s[i] + 1 == s[i + 1] for i in (2, 5))
                    )
            paths = nxt
    return paths


def test_continuity_and_single_read_control():
    _, slots = w.first.d.launch.n.chart()
    assert not any(slots[437:] == 5)
    front = histories(w.START, range(13, 20), slots)
    back = histories(w.END, range(26, 19, -1), slots)
    both = {p: front[p] or back[p] for p in front.keys() & back.keys()}
    assert len(both) == 42
    yes = [bad for p, bad in both.items() if p.isdisjoint(w.CHECK)]
    assert yes == [False] * 7
    for seat in range(438, 456):
        for value in (True, False):
            if any((seat in p) == value and not bad for p, bad in both.items()):
                assert any((seat in p) == value and bad for p, bad in both.items())


def test_cut_cost_and_reversal():
    for side, charges in (("N", [-1, 2, -1]), ("P", [2, 2, -1])):
        triples = [set(permutations([1, 1, n - 2])) for n in charges]
        minimum = 100
        for order in product(*triples):
            c = np.cumsum(sum(order, ())) - sum(charges)
            assert c[2] ** 2 == c[5] ** 2 == 1
            minimum = min(minimum, c @ c + 2 * (c[2] ** 2 + c[5] ** 2))
        assert minimum == 16
        for row in json.loads(w.OUT.read_bytes())[side]["rows"]:
            q = np.array([w.Q[a] for a in row["labels"]])
            assert q.reshape(3, 3).sum(1).tolist() == charges
            u, v = [np.array(p) for p in (w.START, w.END)]
            assert sum(
                a * b * (abs(u[i] - u[j]) - abs(v[i] - v[j]))
                for i, a in enumerate(q)
                for j, b in enumerate(q)
                if i < j
            ) == (1 if side == "N" else 4)
            for p, cost in [(w.START, 15), (w.END, row["terminal"])]:
                x = np.zeros(456, dtype=int)
                x[list(p)] = q
                assert sum((x.cumsum() - sum(q)) ** 2) == cost + 444 * sum(q) ** 2


@cache
def check_turn(a, b):
    h = np.diag([a * a, b * b]) / 108 + np.pi / 4 * np.array([[1, -1], [-1, 1]])
    return expm(-1j * h)[:, 0]


def direct(labels, slots, support):
    # Apply the same layer in opposite edge order. Use separate active
    # cut exponentials and the phase of each remaining inactive cut.
    data = {w.word(w.START, labels): 1}
    schedule = w.events(slots)
    for n in range(13, 27):
        rows = [i for i, x in enumerate(schedule) if x[0] == n]
        active = [schedule[i][1] - w.LEFT for i in rows[1:] if schedule[i][1] >= w.LEFT]

        def cuts(state):
            return np.cumsum([w.Q[a] for a in state]) - sum(w.Q[a] for a in state)

        for u in data:
            p = cuts(u)
            p[active] = 0
            data[u] *= np.exp(-1j * (p @ p) / 108)
        for i in active[::-1]:
            out = {}
            for u, z in data.items():
                v = u[:i] + (u[i + 1], u[i]) + u[i + 2 :]
                a, b = check_turn(int(cuts(u)[i]), int(cuts(v)[i]))
                out[u] = out.get(u, 0) + a * z
                out[v] = out.get(v, 0) + b * z
            data = out
        data = {
            x: y
            for x, y in data.items()
            if tuple(j for j, a in enumerate(x, w.LEFT) if a) in support[rows[-1] + 1]
        }
    return abs(data[w.word(w.END, labels)]) ** 2


def test_replay_and_bounds():
    _, slots = w.first.d.launch.n.chart()
    support = w.paths(slots)
    actual = w.report()
    expected = json.loads(w.OUT.read_bytes())
    for side in "NP":
        current = actual[side]
        for row in current["rows"]:
            p = direct(row["labels"], slots, support)
            assert abs(row["conditional"] - p) < 1e-16
            assert 4e-7 < p < 2.6e-6
        for key in ("initial", "final", "high"):
            vals = current[key]
            np.testing.assert_allclose(vals, expected[side][key], atol=10, rtol=0)
            a, b, c, d = vals
            avg = (a + b) / 2
            low = avg - np.hypot((a - b) / 2, np.hypot(c - avg, d - avg))
            floor = (
                {"initial": 600000, "final": 1100000, "high": 2200000}[key]
                if side == "N"
                else (9000000 if key == "initial" else 10000000)
            )
            assert low > floor
