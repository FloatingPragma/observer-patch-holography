"""Forward propagation of raw mirror settings, independent of the lag calculation."""

import json
from fractions import Fraction as F
from itertools import product
from types import SimpleNamespace

from . import q_triangle as trial

ERROR = F(1, 100000)
THRESHOLD = F(1, 40000)


def patch(g, ports, last):
    # Include every dipole in the initial closure before its first field write.
    q = trial.ext.q
    _, h, s, ids = q.apparatus()
    edges = set(ports)
    for i in ids:
        edges.update(q.sharp(h, s, i, False))
    size = len(g.area)
    seen, _ = trial.ext.extend(g, edges, last // 2)
    assert len(g.area) == size
    ordered = sorted(seen)
    new = {a: b for b, a in enumerate(ordered)}
    return SimpleNamespace(
        area=[g.area[i] for i in ordered],
        boundary=[g.boundary[i] for i in ordered],
        index={d: new[i] for d, i in g.index.items() if i in seen},
    )


def signal(g, state, sender, mirrors, n, read=None):
    # Fresh copies for each sign and stop. Mirrors stay powered.
    result = [F()] * n
    for launch in (1, -1):
        e, z = state[0].copy(), state[1].copy()
        for t in range(n):
            turns = [(d, sign * e[d]) for d, sign in mirrors]
            if t == 0:
                turns.append((sender, F(launch)))
            for edge, value in turns:
                for dart, sign in ((edge, -1), (edge[::-1], 1)):
                    i = g.index[dart]
                    z[i] += sign * value / g.area[i]
            e, z = trial.ext.q.fb.step(g, (e, z))
            result[t] += launch * e[sender if read is None else read] / 2
    return result


def echo(g, state, sender, mirror, n):
    plus, minus = (signal(g, state, sender, [(mirror, x)], n) for x in (1, -1))
    odd = [(a - b) / 2 for a, b in zip(plus, minus, strict=True)]
    return odd, [a - b for a, b in zip(plus, odd, strict=True)]


def front(values, expected, error=ERROR):
    assert all(x == 0 for x in values[:-1])
    assert values[-1] == F(expected)
    assert error < THRESHOLD < abs(values[-1]) - error


def test_receipt_and_registered_edges():
    book = trial.report()
    assert json.loads(trial.OUT.read_bytes()) == book
    assert book["first_Q_BK"] == {
        "AD": ["0", "-1"],
        "AC": ["2/9", "-13/9"],
        "BD": ["-2/9", "-13/9"],
        "BC": ["0", "-17/9"],
    }
    assert book["mixed_3_Q_BK"] == ["-2", "-2"]
    g, _ = trial.panel()
    ports = trial.Q + trial.BK
    assert len(set(sum(ports, ()))) == 12
    assert {g.index[d] for x in trial.Q for d in (x, x[::-1])}.isdisjoint(
        g.index[d] for x in trial.BK for d in (x, x[::-1])
    )
    for word, (e, _) in trial.starts(g):
        assert [str(e[d[::-1]]) for d in (trial.Q[0], trial.BK[0])] == book[
            "first_Q_BK"
        ][word]
    for i, ((x, y), record) in enumerate(
        zip(trial.SIDES, book["sides_and_bridge"], strict=True)
    ):
        n = 3 if i < 6 else 5
        assert record["direct"] == ("-1" if i < 6 else "-1/18")
        assert record["odd_write"] == n - 1 and record["even_write"] == n
        small = patch(g, (x, y), n)
        for _, state in trial.starts(small):
            for j, (sender, mirror) in enumerate(((x, y), (y, x))):
                front(
                    signal(small, state, sender, [], n // 2, mirror), record["direct"]
                )
                odd, mean = echo(small, state, sender, mirror, n)
                off = signal(small, state, sender, [], n)
                even = [a - b for a, b in zip(mean, off, strict=True)]
                front(odd[:-1], record["odd"])
                front(even, record["even_by_sender"][j], 2 * ERROR)
                front(off[:1], F(record["even_by_sender"][1 - j]) / F(record["odd"]))


def test_two_mirrors():
    g, _ = trial.panel()
    for sender, x, y in (trial.Q, trial.BK):
        small = patch(g, (sender, x, y), 3)
        for _, state in trial.starts(small):
            mixed = [F()] * 3
            for a, b in product((1, -1), repeat=2):
                obs = signal(small, state, sender, [(x, a), (y, b)], 3)
                for t, v in enumerate(obs):
                    mixed[t] += a * b * v / 4
            front(mixed, -2)


def test_opposite_orders():
    g, _ = trial.panel()
    book = trial.report()
    for name, ports in trial.SWITCH.items():
        control = book["switch"][name]
        ts = control["round_trips"]
        assert ts == ([4, 2, 2, 6] if name == "Q" else [2, 4, 6, 4])
        assert (ts[0] - ts[1]) * (ts[2] - ts[3]) < 0
        for k, (sender, mirror) in enumerate(product(ports[:2], ports[2:])):
            small = patch(g, (sender, mirror), ts[k])
            for _, state in trial.starts(small):
                odd, _ = echo(small, state, sender, mirror, ts[k])
                front(odd, control["odd"][k])
                front(
                    signal(small, state, sender, [], ts[k] // 2, mirror),
                    control["direct"][k],
                )


def test_unresolved_endpoint_delays():
    # Set the common write duration to one. Every corner in a given
    # triangle has the same unknown nonnegative terminal time b=w.
    for left, right in ((F(1), F(1)), (F(1, 2), F(3, 4)), (F(3, 4), F(1, 2))):
        for leg in (left, right):
            wait = 1 - leg
            assert 2 * leg + 2 * wait == 2
            assert 3 * leg + 3 * wait == 3
            assert leg + wait == 1  # bare self delay plus waiting
        bridge = 1 + (left + right) / 2
        assert 2 * bridge + (1 - left) + (1 - right) == 4
