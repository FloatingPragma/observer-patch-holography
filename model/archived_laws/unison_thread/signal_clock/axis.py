"""Clock comparisons under variable central lapse. Exact bounds, no fits."""

import json
from fractions import Fraction as Q
from pathlib import Path

from ..clock_past.certify import check, mates, successors
from ..clock_past.fresh import packet

HERE = Path(__file__).parent


def sinh(x):
    """Rational enclosure by six terms and a geometric majorant."""
    x = Q(x)
    check(0 < x <= 3, "series domain")
    term, lo = x, x
    for j in range(2, 12, 2):
        term *= x**2 / (j * (j + 1))
        lo += term
    ratio = x**2 / (12 * 13)
    return lo, lo + term * ratio / (1 - ratio)


def threshold():
    def poly(w):
        return 34968 * w**4 - 34970 * w**2 + 1

    a, b = Q("1.000014299094"), Q("1.000014299095")
    check(poly(a) < 0 < poly(b), "threshold bracket")
    return [str(a), str(b)]


def four():
    k, offset, e = Q("0.0017"), 325, Q("0.0000001")
    events = {
        15: (6 + e, 25 + e),
        16: (8 + e, Q("25.5")),
        109: (Q("100.5"), 119 - e),
        110: (101 - e, 121 - e),
    }
    check(3 * sinh(k * (offset - 1))[0] ** 2 > 1, "dominant energy")
    check(sinh(k * (offset + 121))[1] ** 2 < Q("0.7"), "upper time")
    for u, v in events.values():
        check(6 <= u < v <= 121 and k * (v - u) / 2 > Q(".014"), "radar range")
    lower = 1 + Q(".014") ** 2 * Q(3, 17)
    check(lower > Q("1.00003"), "radial gain")
    slack = []
    for i, j in [(15, 16), (16, 109), (109, 110)]:
        u, v = events[i]
        x, y = events[j]
        d = (x - u) * (y - v)
        check(x > u and y > v and d < (j - i) ** 2, "flat control")
        margin = Q("1.00003") * d - (j - i) ** 2
        check(margin > 0, "insufficient time")
        slack.append(str(margin))
    return events, dict(
        k=str(k),
        offset=offset,
        radar={str(j): [str(u), str(v)] for j, (u, v) in events.items()},
        radial_squared_duration_surplus_lower=slack,
        required_sup_W_strict_threshold=threshold(),
    )


def repeated():
    # In units of k*t, u and v vary around -sinh(2), +sinh(2).
    k, center = Q("0.2"), Q("68.5")
    a, b = sinh(10 * k)
    spread = sinh(k)[1]
    check(sinh(Q("9.5") * k)[1] < a - spread, "inner edge")
    check(b + spread < sinh(Q("10.5") * k)[0], "outer edge")
    return dict(
        k=str(k), offset=str(-center), k_radius="sinh(2)", required_sup_W_above=2
    )


def verify(n, graph, rows):
    """Check both directions for every A close against each selected B close."""
    for j, (u, v) in rows.items():
        x = (j, 1279)
        for i in range(1, n + 1):
            a = (i, 0)
            check(bool(graph[a][1] & graph[x][0]) == (i <= u), "outbound mismatch")
            check(bool(graph[x][1] & graph[a][0]) == (i >= v), "inbound mismatch")
    return n * len(rows)


def report():
    _, d = packet.load()
    reverse = mates(d["labels"], d["words"], d["sign"])
    n = len(reverse)
    check(n == 443, "wrong delivery")
    for j, h in [(15, 1279), (25, 0), (101, 0), (110, 1279), (68, 1279)]:
        check(d["sign"][j - 1, h] == -1, "sign")
    rows, dec = four()
    weak = repeated()
    # Any points strictly inside these two unit brackets yield the same order.
    mid = {j: (Q("58.5"), Q("78.5")) for j in (67, 68, 69)}
    graph = successors(
        reverse,
        [(i, 0) for i in range(1, n + 1)] + [(j, 1279) for j in rows | mid],
    )
    dec["pairs"] = verify(n, graph, rows)
    weak["pairs"] = verify(n, graph, mid)
    return dict(
        sphere=packet.KEY,
        source=packet.digest(packet.HERE / "view" / "order.npz"),
        A=0,
        B=1279,
        dominant_four=dec,
        weak_repeated=weak,
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=1))
