"""Order tests on the signed books and synthetic free flight controls."""

from bisect import bisect_left, bisect_right
from collections import Counter, defaultdict
from fractions import Fraction as Q
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
SIX = run_path(str(HERE / "five.py"))
RESIDUAL = run_path(str(HERE / "flights.py"))["residual"]
PANEL = run_path(str(SIX["EX"] / "check_fit.py"))["test"]
RING = (1, 2, 3, 4, 5, 6)


def walk(edge, route, start, later):
    # Earliest possible arrival going forward or latest going backward.
    t = start
    for pair in zip(route, route[1:]):
        send, receive = edge[pair]
        if later:
            j = bisect_right(send, t)
            if j == len(send):
                return None
        else:
            j = bisect_left(send, t) - 1
            if j < 0:
                return None
        t = receive[j]
    return t


def record(row, plan, count):
    received, sent = PANEL(row, plan)
    books = tuple(map(bytes.fromhex, row[7]))
    pairs = SIX["C"]["G"]["ROUTES"](row[0], books)
    dates = []
    for w, a, b in zip(books, received, sent, strict=True):
        x, y = iter(a), iter(b)
        t = [next(x) if op >= 3 else next(y) for op in w]
        assert t == sorted(t) and len(t) == len(a) + len(b)
        dates.append(t)
    edge = defaultdict(lambda: ([], []))
    for i, line in enumerate(pairs):
        for v, j, u in line:
            assert dates[i][v] == dates[j][u] + 1
            emit, arrive = edge[j, i]
            assert not emit or (u > emit[-1] and v > arrive[-1])
            emit.append(u)
            arrive.append(v)
            count["links"] += 1
    assert len(edge) == 16
    for sign in (-1, 1):
        for pos in range(6):
            route = [RING[(pos + sign * i) % 6] for i in range(7)]
            back = route[::-1]
            first = edge[tuple(route[:2])]
            for start, arrival in zip(*first, strict=True):
                # Forward first send fixed. Reverse first send strictly earlier.
                end = walk(edge, route[1:], arrival, True)
                other = walk(edge, back, start, False)
                count["starts"] += 1
                if end is None or other is None:
                    continue
                count["complete"] += 1
                assert end != other
                count["reversals"] += int(end < other)
                i = route[0]
                assert dates[i][end] >= dates[i][start] + 6
                assert dates[i][other] <= dates[i][start] + 6
                count["ties"] += int(dates[i][end] == dates[i][other])


def ring():
    t, c, u = (SIX[k] for k in ("T", "C", "U"))
    count = Counter()
    for rows, plan in (
        (t["records"]() + c["records"](), t["plan"]),
        (u["records"](t), u["H"]["orders"]),
    ):
        for row in rows:
            record(row, plan, count)
            count["settings"] += 1
    print(dict(count))
    assert count == {
        "settings": 704,
        "links": 1001792,
        "starts": 576576,
        "complete": 524832,
        "reversals": 0,
        "ties": 0,
    }
    return count


def arrival(u, a, b, lower, upper, error=0):
    # The residual increases in arrival and decreases in emission.
    assert 0 < u - error <= u + error < lower < upper <= 8
    assert RESIDUAL(u - error, lower, a, b)[1] < 0
    assert RESIDUAL(u + error, upper, a, b)[0] > 0


def probes():
    # Three free rays. Labels B, C, D index the launch constants.
    pos = (0, Q(1, 8), Q(-1, 4))
    inverse_square = (1, Q(3, 2), 1)
    eps = Q(1, 10000)
    for i, j, emission, center in (
        (0, 1, 2003, 20636),
        (1, 2, 2068, 39371),
        (2, 0, 3940, 52742),
        (0, 2, 2000, 25930),
        (2, 1, 2590, 31634),
        (1, 0, 3160, 52857),
    ):
        d = Q((pos[i] - pos[j]) ** 2)
        arrival(
            Q(emission, 1000),
            inverse_square[i] / d,
            inverse_square[j] / d,
            (center - 5) * eps,
            (center + 5) * eps,
            eps,
        )
    # Bounds on the six local comparisons, including the emission uncertainty.
    for early, late in (
        (20001, 20029),
        (20641, 20679),
        (39376, 39399),
        (25901, 25925),
        (31601, 31629),
        (52747, 52852),
    ):
        assert early < late

    # Two free rays with an ordered pilot, at the same profile strength.
    for a, b, u, v in (
        (260, 256, 60004, 65963),
        (256, 260, 60000, 64449),
        (256, 260, 65968, 71122),
        (260, 256, 64445, 71137),
    ):
        arrival(u * eps, a, b, (v - 1) * eps, (v + 1) * eps)
    assert 60000 < 60004 and 65964 < 65968 and 64445 < 64448 and 71123 < 71136
    print("Six triangle flights and four ordered pilot flights passed")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    probes()
    ring()
