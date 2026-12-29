"""Ask for an old clock mark by a fixed sequence of ordinary paid turns."""

from array import array
from collections import Counter

# Selected on 1505/14 by a shortest path in the low-mark subgraph.
# Fix in every inquiry before either arm is released.
ROUTE = (
    3697,
    3892,
    3699,
    3894,
    3701,
    3896,
    3705,
    3900,
    4101,
    4306,
    4517,
    4732,
    4521,
    4736,
    4523,
    4738,
    4525,
    4314,
    4113,
    3912,
    3721,
    3530,
    3383,
    3200,
    3379,
    3196,
    3375,
    3192,
    3017,
    2844,
    3009,
    2836,
    2671,
    2508,
    2353,
    2200,
    2055,
    1912,
    1777,
    1644,
    1519,
    1396,
    1281,
    1168,
    1063,
    960,
    865,
    774,
    689,
    608,
    533,
    462,
    397,
    338,
    283,
    234,
    189,
    150,
    115,
    82,
    57,
    34,
    19,
    8,
    3,
    0,
)


def inquiry(radial, native, bank, muted):
    grants = Counter({h: 3 for h in ROUTE[:-1]})
    copy = radial["reserve"](bank, grants)
    native["advance"](copy, grants, limit=0)
    start = native["checkpoint"](copy)
    stamps = []
    hops = []
    for index, (home, peer) in enumerate(zip(ROUTE, ROUTE[1:])):
        side = copy.near[home].tolist().index(peer)
        if muted and index == len(ROUTE) // 2:
            continue
        before = int(copy.sent[home, side])
        c = int(copy.credit[peer])
        native["pay"](copy, array("i", [home] * 3))
        ordinal = int(copy.sent[home, side])
        assert ordinal == before + 1 and int(copy.credit[peer]) == c + 1
        hops.append([home, side, ordinal, peer, c + 1])
    zero = int(bank.credit[0])
    for credit in range(zero + 1, int(copy.credit[0]) + 1):
        stamps.append([credit, int(copy.front[0, credit - 1])])
    return dict(hops=hops, dates=stamps, words=native["since"](copy, start))
