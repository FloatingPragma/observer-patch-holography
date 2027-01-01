"""Can 77 predict a difference between waits hidden inside two receipts at 46?"""

from collections import deque
from fractions import Fraction
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent.parent
R = run_path(str(HERE / "read.py"))
T, P, S = R["T"], R["P"], R["S"]
F = run_path(str(HERE.parents[7] / "openRSI/switch/fixed_legs.py"))

# (observer, peer, directed ordinal). A minus sign denotes issue.
# Except for the last, these are spans whose transfer is being tested.
STRETCHES = [
    ((31, -46, 36), (31, -46, 37)),
    ((27, -46, 36), (27, -46, 37)),
    ((31, -50, 36), (31, -46, 37)),
    ((50, 31, 36), (50, -77, 31)),
    ((100, -77, 23), (100, -71, 23)),
    ((71, 100, 23), (71, -46, 30)),
    ((27, 46, 37), (27, -46, 37)),
    ((46, 71, 30), (46, -27, 37)),
]

# Artificial dates, in STRETCHES order. Only used to prove consistency.
PINS = [
    [
        (860, 948),
        (858, 946),
        (866, 948),
        (867, 878),
        (876, 880),
        (881, 882),
        (885, 946),
        (883, 884),
    ],
    [
        (887, 975),
        (889, 977),
        (893, 975),
        (894, 905),
        (907, 911),
        (912, 913),
        (916, 977),
        (914, 915),
    ],
]


def dates(data, owner, arcs, graph, pins):
    """Impose selected lower bounds on the existing fixed-flight witness."""
    trial = F["construct"](data, owner, arcs, F["visit_order"](graph), F["STRICT"])
    lag = {e: t - trial[owner[e]] for e, t in trial.items()}
    times = {q: trial[q] for q in arcs}
    todo = deque()
    for e, t in pins.items():
        q = owner[e]
        if times[q] < t - lag[e]:
            times[q] = t - lag[e]
            todo.append(q)
    while todo:
        q = todo.popleft()
        for a, b in arcs[q]:
            r = owner[b]
            lo = times[q] + lag[a] + 1 - lag[b]
            if times[r] < lo:
                times[r] = lo
                todo.append(r)
    assert all(times[owner[e]] + lag[e] == t for e, t in pins.items())
    # Double to give one unit of slack for a control.
    return {e: 2 * (times[q] + lag[e]) for e, q in owner.items()}


def read(device, trial, variant):
    w = R["unpack"](device, trial)
    grants = {u: 7 for u in (0, 5, 12, 25, 27, 29, 44, 71)} | {
        14: 6,
        46: 8,
        31: 4,
        50: 11,
    }
    assert R["forward"](device, grants) == w
    logs = {v: P["log"](w, device[1], v) for v in w}
    event = {
        (u, v if inc else -v, n): (u, i)
        for u, L in logs.items()
        for i, (_, inc, v, n) in enumerate(L)
        if v
    }
    g = T["H"]["graph"](w, device[2])
    data = w, g, None, None
    owner, arcs, graph = F["payments"](data)
    stretches = []
    pins = {}
    for (a, b), (x, y) in zip(STRETCHES, PINS[variant], strict=True):
        u, i = event[a]
        v, j = event[b]
        assert u == v and i < j
        stretches.append(logs[u][i : j + 1])
        pins[event[a]] = x
        pins[event[b]] = y
    for j in (36, 37):
        i = event[46, -71, j][1]
        peers = [(peer, n) for t, inc, peer, n in logs[46][i - 1 : i + 2] if inc]
        assert peers == ([(31, j), (27, j)] if variant else [(27, j), (31, j)])
        assert logs[46][i - 1][0] == 186 + 3 * (j - 36)
    assert [(logs[46][event[46, v, n][1]]) for v, n in [(71, 30), (-27, 37)]] == [
        (188, 1, 71, 30),
        (188, 0, 27, 37),
    ]
    assert (
        logs[27][event[27, 46, 37][1]][0] == 206
        and logs[27][event[27, -46, 37][1]][0] == 208
    )
    assert event[46, -27, 37][1] == event[46, 71, 30][1] + 1
    for u, v, j in [
        (77, 50, 31),
        (77, 100, 23),
        (50, 31, 36),
        (71, 100, 23),
        (46, 71, 30),
        (46, 31, 36),
        (46, 31, 37),
        (46, 27, 37),
        (27, 46, 37),
    ]:
        assert owner[event[u, v, j]] == event[v, -u, j]
    assert len(g) == (9820, 9752)[variant] and len(stretches[6]) == 6
    previous = event[27, 44, 29]
    assert logs[27][previous[1]][:2] == (205, 1)
    assert [(peer, n) for t, inc, peer, n in logs[77] if inc and t in (113, 114)] == (
        [(50, 31), (100, 23)] if variant else [(100, 23), (50, 31)]
    )
    original = dates(data, owner, arcs, graph, pins)
    # Shift the complete turnaround at 27 in B, along with each contact's other end.
    part = {
        owner[27, i] for i in range(event[27, 46, 37][1], event[27, -46, 37][1] + 1)
    }
    incoming = owner[event[27, 46, 37]]
    readings = []
    for shift in (set(), part, {incoming}):
        table = {e: t + int(variant and owner[e] in shift) for e, t in original.items()}
        F["verify"](data, table, (2, 16, 1))
        changed = {e for e in table if table[e] != original[e]}
        if variant and shift == {incoming}:
            assert changed == {event[46, -27, 37], event[27, 46, 37]}
            assert (
                table[event[27, 46, 37]] - table[previous]
                == original[event[27, 46, 37]] - original[previous] + 1
            )
        if variant and shift == part:
            assert {e for e in changed if e[0] == 46} == {incoming, event[46, 27, 37]}

        def t(u, v, n):
            return table[event[u, v, n]]

        def gap(j):
            return t(46, 31, j) - t(46, 27, j)

        M = t(77, 50, 31) - t(77, 100, 23)
        U = t(77, 50, 31) - t(31, -50, 36)
        V = t(46, 71, 30) - t(77, 100, 23)
        J = t(46, 31, 37) - t(31, -50, 36)
        G = t(46, 27, 37) - t(46, -27, 37)
        wait = t(46, -27, 37) - t(46, 71, 30)
        assert gap(37) == M + J - U - V - G - wait
        W = t(31, -50, 36) - t(46, 31, 36)
        L = t(46, 71, 30) - t(46, 31, 36)
        assert L == W + U + V - M
        assert (G < t(46, 27, 37) - t(46, 71, 30)) if not variant else G > -gap(37)
        readings.append((M, L, gap(37), wait, W + U + V, J - U - V - G, G))
    print(len(g), "signed entries", readings)
    return stretches, readings


def check():
    source = T["read"](HERE.parents[4] / "source.json.gz")
    data = T["read"](HERE / "orders.json.gz")
    (p, a), (q, b) = [
        read(R["calibrate"](source[k], data[k]["high"]), data[k]["4-11"], v)
        for v, k in enumerate(R["ARMS"])
    ]
    assert p == q
    for idx, (x, y) in enumerate(zip(a, b, strict=True)):
        rate = Fraction(y[1] - x[1], x[0] - y[0])
        assert rate == 1
        predicted = x[2] - y[2] - rate * (x[0] - y[0])
        assert predicted == (0, 1, 0)[idx]
        assert y[3] - x[3] == (0, 1, 1)[idx]
        assert x[4] == y[4] and (x[5] == y[5]) == (idx != 2)
    assert a[0][6] == b[0][6] == 126
    # Pricing just these receipt gaps as counts predicts an impossible wait.
    rate = Fraction(2 - 1, 1 - (-1))
    assert (1 - (-1)) - rate * (1 - (-1)) == 1


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
