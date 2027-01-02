"""Two local intervals and sharp bounds for delivery in the 1486 record."""

from fractions import Fraction as Q
from math import lcm
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE / "rate_transfer.py"))
D = R["D"]


def legs(rows, reverse):
    """Trace the single unit, checking local door order and every match."""
    path = []
    for row in rows:
        books = {u: iter(bytes.fromhex(w)) for u, w in zip(D, row, strict=True)}
        u = 10
        while u:
            k = next(books[u])
            assert k < 3
            v = D[u][k]
            if v:
                assert next(books[v]) == 3 + R["S"]["SLOTS"][reverse, v].index(u)
            path.append((u, v))
            u = v
        assert all(next(book, None) is None for book in books.values())
    return path


def intervals(path):
    issued = {u: [] for u in D}
    received = {u: [] for u in D}
    count = dict.fromkeys(D, 0)
    for u, v in path:
        count[u] += 1
        if v:
            count[v] += 1
            leg = (u, count[u], v, count[v])
            issued[u].append(leg)
            received[v].append(leg)
        else:
            issued[u].append(None)

    def reach(u, start, route):
        # The first dispatch after the local entry on each successive book.
        for dest in route:
            _, _, u, start = next(
                x for x in issued[u] if x and x[1] > start and x[2] == dest
            )
        return start

    def a(i):
        return received[19][i - 1][3]

    def b(i):
        return received[40][i - 1][3]

    assert len(received[19]) == 96 and len(received[40]) == 216
    early, late = (received[40][j - 1] for j in (58, 200))
    assert (early, late) == ((23, 344, 40, b(58)), (23, 1196, 40, b(200)))
    assert issued[23][171] == early and issued[23][597] == late
    assert len(issued[23]) == 648
    assert reach(19, a(26), (8, 21, 38, 23)) < early[1] < late[1]
    assert reach(23, late[1], (10, 3, 8, 19)) <= a(89)
    assert reach(40, b(193), (23, 10, 23, 38, 21, 8, 19)) <= a(86)
    assert 142 * 4 - 63 * 9 == 1 and 135 * 4 == 60 * 9

    # Additional assumption for this control only. Serial admission order.
    flights = [v for _, v in path if v]
    aa, bb = ([i for i, v in enumerate(flights) if v == u] for u in (19, 40))
    assert bb[65] - aa[29] == 2 and aa[91] - bb[206] == 3
    assert 9 * 30 - 4 * 66 == 6 and 9 * 92 - 4 * 207 == 0


def witness(path, t, h, extra, b, gap=0, serial=False):
    """Translate every entry by 864 per lap. t is 26 times the phase tolerance."""
    scale = lcm(*(x.denominator for x in (t / Q(26), h, extra, b, gap)))
    step = int(scale * gap)
    lap = 864 * scale
    periods = {19: 9 * scale, 40: 4 * scale}
    error = {u: int(p * t / Q(26)) for u, p in periods.items()}
    origin = {19: 0, 40: int(scale * b)}
    last = dict.fromkeys(D, -10000 * scale)
    previous = None
    for j in range(3):
        number = {19: 0, 40: 0}
        trace = []
        for u, v in path:
            start = (max(last.values()) if serial else last[u]) + step
            if v:
                # Translate the issue and receipt together to clear the
                # two previous entries and any receipt window lower bound.
                delay = int(
                    scale * (h + (extra if v == 40 and number[v] == 199 else 0))
                )
                end = max(start + delay, last[v] + step)
                if v in periods:
                    number[v] += 1
                    centre = lap * j + origin[v] + number[v] * periods[v]
                    end = max(end, centre - error[v])
                    assert end <= centre + error[v]
                start = end - delay
                assert end >= last[v] + step
                last[v] = end
            assert start >= last[u] + step
            last[u] = start
            trace.append((start - lap * j, end - lap * j if v else None))
        assert number == {19: 96, 40: 216}
        if j == 2:
            assert trace == previous
        previous = trace


def check():
    data = R["read"](
        "cycles.json.gz",
        "e28c0ed162301200042b44fa5514c11dd88c4a62b44c1279f4c6e2832779f3fc",
    )
    paths = []
    for key, rows, _ in data:
        if key[3] != 1:
            continue
        assert rows[:1040] == rows[1040:] and len(rows) == 2080
        p = legs(rows[:1040], key[0])
        intervals(p)
        paths.append(p)
    assert len(paths) == 2 and paths[0] == paths[1]
    path = paths[0]
    # Vertices of the two planar pieces of max(0,1-t+8h).
    cap = Q(26, 25)
    corners = [
        (0, 0, 1, 2),
        (1, 0, 0, Q(3, 2)),
        (cap, 0, 0, Q(3, 2)),
        (cap, Q(1, 200), 0, Q(301, 200)),
        (cap, Q(13, 150), Q(49, 75), Q(287, 150)),
    ]
    for t, h, extra, b in corners:
        assert 12 * h <= t and extra == max(0, 1 - t + 8 * h)
        witness(path, t, h, extra, b)
    g = Q(1, 1000000)
    witness(path, cap, Q(1, 500), 0, Q(3, 2), g)
    witness(path, cap, Q(1, 100), Q(1, 20), Q(307, 200), g)
    witness(path, 6, 0, 0, 3, serial=True)
    witness(path, Q(156, 25), Q(1, 100), 0, 3, g, serial=True)
    print("63 gaps at 19 enclose 426 dispatch gaps at 23. 40 records 142 gaps.")
    print(
        "Both priorities. Five boundary witnesses, two strict witnesses, serial control."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    check()
