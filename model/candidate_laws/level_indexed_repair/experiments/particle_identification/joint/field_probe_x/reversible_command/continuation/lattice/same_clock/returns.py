"""Three local return windows and a positive control on the matched books."""

from fractions import Fraction

N, W = 33358336, 32670721
# N issue, W receipt, W return issue, N receipt.
SHORT = ((1929, 644, 880, 737), (2559, 854, 1165, 979))
LONG = (
    (3513, 1172, 1672, 1353),
    (53346, 17783, 24052, 20474),
    (83325, 27776, 37240, 32069),
)


def crossing(ledger):
    # Local order follows restriction to one book, never the order of unrelated tickets.
    w, n = [], []
    edges = set()
    for u, v, _, _, d, c in ledger:
        for site, events in ((W, w), (N, n)):
            if u == site:
                events.append(-d)
            if v == site:
                events.append(c)
        if {u, v} == {N, W}:
            edges.add((u, d, v, c))
    assert {(W, 1138, N, 958), (N, 2508, W, 837), (W, 1141, N, 961)} <= edges
    assert w[w.index(836) : w.index(-1141) + 1] == [
        836,
        -1138,
        837,
        -1139,
        838,
        -1140,
        839,
        -1141,
    ]
    assert n[n.index(958) : n.index(961) + 1] == [
        958,
        -2506,
        -2507,
        959,
        -2508,
        -2509,
        960,
        -2510,
        -2511,
        -2512,
        -2513,
        -2514,
        961,
    ]


def dated(ledger, t):
    """For the p=8 control. Collect only N dates and communication constraints."""
    last, run = 0, 0
    limits = {}
    for u, v, _, _, d, c in ledger:
        if u == N:
            run += 1
            assert run <= 7
            limits[u, d] = last + run
        if v == N:
            last += 8 if run else t
            run = 0
            limits[u, d] = last
    return limits


def consistent(ordinary, changed, t):
    """One possible common dating of all exterior books, fixing N origins together."""
    left, right = dated(ordinary, t), dated(changed, t)
    assert left.keys() == right.keys()
    lower = {}
    # Every incoming at a leaf is from N. A leaf's outbound ticket either
    # returns to N or ends at a passive buyer. Buyers have no deadlines.
    for u, v, _, _, d, c in ordinary:
        if u == N:
            lower[v] = max(lower.get(v, -1), left[u, d], right[u, d])
        elif v == N and lower.get(u, -1) >= min(left[u, d], right[u, d]):
            return False
    return True


def inspect(ledger, windows):
    """Read enclosure labels and the intervening receipt types on N."""
    wanted = SHORT if len(windows) == 144 else LONG
    gap = {}
    turns = {}
    last_n = last_w = None
    run = 0
    for u, v, _, _, d, c in ledger:
        if u == N:
            run += 1
            last_n = (d, c) if v == W else None
        if v == N:
            if u == W and run == 7 and last_n is not None and last_w == last_n:
                turns[c] = (*last_n, d, c)
            gap[c] = run
            run = 0
        if W in (u, v):
            last_w = (d, c) if u == N else None
    assert tuple(turns[a[-1]] for a in wanted) == wanted
    return tuple(
        sum(gap[i] == 0 for i in range(left[-1] + 1, right[-1] + 1))
        for left, right in zip(wanted, wanted[1:])
    )


def verify(ordinary, changed, old, new, count):
    assert all(x == 0 for x in inspect(ordinary, old))
    if len(old) == 144:
        crossing(ordinary)
        crossing(changed)
        assert inspect(changed, new) == (1,)
        assert 8 - 2 > 2 * (8 - 7)
    else:
        assert inspect(changed, new) == (count, 0)
    assert consistent(ordinary, changed, 8)
    if len(old) == 144 or count == 12:
        assert not consistent(ordinary, changed, 2)
    assert threshold() > Fraction(1, 2)


def threshold(width=Fraction(1)):
    """Necessary t/p for a shared W ratio, given each bracket's width in periods."""
    assert 0 < width <= 1
    d = LONG[1][-1] - LONG[0][-1]
    f = LONG[2][-1] - LONG[1][-1]
    assert (d, f) == (19121, 11595)
    # Even allowing arbitrary relative scale, t/p <= 1/2 cannot work.
    assert Fraction(d - 6 + 1, f - 1) < Fraction(d - 1, f + 1)
    bound = 1 - Fraction(2 * (d + f) * width, 12 * (f + width))
    assert (d - width) * (f - width) == (d - 12 * (1 - bound) + width) * (f + width)
    return bound
