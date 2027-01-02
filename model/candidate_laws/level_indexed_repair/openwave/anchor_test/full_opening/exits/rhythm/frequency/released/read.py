"""Price and clock seven unassisted discharges. Challenge timing and preparation."""

from collections import Counter
from gzip import decompress
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
F = run_path(str(HERE.parent / "read.py"))
X, D, P, V = F["X"], F["D"], F["P"], F["V"]
PRIMER = [0] * 4 + [1] * 17
LOADS = ((240, 240), (402, 240), (240, 402), (456, 456))
RAW = "6fdb2918d9a1a8a5abb130a89f021959f10d33206d3eadc793d196a21169cad3"
LEFT = (313, 53, 121)
RIGHT = (328, 55, 127)


def cases():
    for p in P:
        for a, b in LOADS:
            yield p, a, b, False
        yield p, 240, 240, True


def target(p):
    if p == (34,):
        return [(313, 53, 122)]
    if set(p) == {34, 37}:
        return [LEFT, RIGHT]
    return [RIGHT] if p else []


def read_window(pages, reports, w=0):
    """Same detectors in each rolling 120-posting / 48-issue window."""
    start = 301 + 120 * w
    low = 120 + 48 * w
    signs = "".join(
        "+" if x >= 251 else str(x - 248) for x in bytes.fromhex(pages["11"])
    )
    assert len(signs) >= start + 119 and reports[-1][0] >= low + 48
    marks = [
        (k, signs[: k - 1].count("1") + 1)
        for k in range(start, start + 120)
        if signs[k - 7 : k] in ("++12+++", "+20+++1")
    ]
    arrivals = []
    for i, (date, count) in enumerate(reports):
        if low <= date < low + 48:
            a, b = reports[i - 2][1], reports[i - 1][1]
            if count - b == 5 or (b - a, count - b) == (4, 3):
                arrivals.append((date, i + 1))
    return marks, arrivals


def rate(marks, arrivals):
    if [i for _, i in marks] == [i for _, i in arrivals]:
        for q in range(3):
            if F["regular"](q, marks, 30) and F["regular"](q, arrivals, 12):
                return q
    return None


def audit():
    raw = decompress((HERE / "books.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == RAW
    C = run_path(str(HERE.parent / "third/read.py"))["C"]
    n_windows = n_marks = bracketed = 0
    for (flip, cold, panel), expected in zip(
        json.loads(raw), (False, True), strict=True
    ):
        assert flip == expected
        slots, h0, first = X["initial"](1744, flip, cold)
        launched = {}
        for ((prep, a, b, early), (setup, lane, pages, reports, probe)), job in zip(
            panel, cases(), strict=True
        ):
            p = tuple(prep)
            assert job == (p, a, b, early)
            h, t = h0, first
            for u in p:
                h, t, _ = X["replay"](h, slots, [u], t)
            # Price the original worker responses without fuel.
            assert F["price"](h) == len(target(p))
            todo = [[u] for u in p]
            todo = [PRIMER] + todo if early else todo + [PRIMER]
            g, turn = h0, first
            for batch, row in zip(todo, setup, strict=True):
                g, turn, book = X["replay"](g, slots, batch, turn)
                assert book == row
            assert lane == turn
            if not early:
                launched.setdefault(p, (g, lane))
                assert launched[p] == (g, lane)
            else:
                doors, side = launched[p]
                assert doors == g and (lane != side) == (p == (37, 34))
                assert rate(*project(g, side)) == len(target(p))
            end, turn, book = X["replay"](
                g, slots, [0] * (a - 4) + [1] * (b - 17), turn
            )
            assert book == pages and h == end
            assert (
                probe
                == X["replay"](end, slots, [26], turn)[2]
                == X["replay"](h, slots, [26], t)[2]
            )
            assert F["measuring"](pages, slots, reports) == read_window(pages, reports)
            if not early:
                book14 = C["Books"](slots, pages)
                assert project(g, lane, True) == read_window(pages, reports)
            for w in range(12 if a == 456 else 1):
                marks, arrivals = read_window(pages, reports, w)
                required = target((37,) if early and p == (37, 34) else p)
                rows = [
                    (m + 30 * j, k + 5 * j, d + 12 * j)
                    for j in range(4 * w, 4 * w + 4)
                    for m, k, d in required
                ]
                assert marks == [(m, k) for m, k, d in rows] and arrivals == [
                    (d, k) for m, k, d in rows
                ], (job, w, marks, arrivals)
                if not early:
                    n_windows += 1
                    n_marks += len(marks)
                    for m, k, d in rows:
                        tick = (
                            41 + 4 * ((m - 301) // 30) + 2 * int((m - 301) % 30 == 27)
                        )
                        ticks = book14.sent[14][11]
                        bounds = book14.bounds
                        assert bounds(book14.bracket(11, m), 14, ticks) == (tick, tick)
                        stop = book14.got[18][11][k - 1]
                        upper = tick + int(p in ((34, 34), (37, 37)))
                        assert bounds(book14.bracket(18, stop), 14, ticks) == (
                            tick,
                            upper,
                        )
                        bracketed += upper == tick
    assert (n_windows, n_marks, bracketed) == (210, 960, 720)
    print(
        "Primary windows, pulses, both ends in one gap",
        n_windows,
        n_marks,
        bracketed,
        flush=True,
    )
    return slots, h0, first


def project(h, lane, cycle=False):
    """Only counts at intakes matter for the two existing pulse readers."""
    h = h.copy()
    balances = [236, 223] + [0] * 36
    credits = issues = 0
    reports = []
    page = bytearray()
    visits = n14 = 0
    prior = {}
    repeat = None
    # Each site pays to the other side only. No arrival pays in this visit.
    while len(page) < 421 or not reports or reports[-1][0] < 168:
        if cycle and repeat is None:
            key = lane, tuple(h), tuple(balances[2:])
            state = visits, len(page), len(reports), issues, n14, *balances[:2]
            if key in prior:
                old = prior[key]
                repeat = tuple(y - x for x, y in zip(old, state))
                assert repeat == (14, 30, 5, 12, 12, -6, -6)
                assert len(page) <= 177 and issues <= 67
            prior[key] = state
        visits += 1
        assert balances[0] >= 3 and balances[1] >= 3
        for u in range(lane, 38, 2):
            n = min(balances[u], 3)
            balances[u] -= n
            if u == 14:
                n14 += n
            if u == 18:
                issues += n
            for _ in range(n):
                d = h[u]
                v = D[u][d]
                h[u] = (d + 1) % 3
                if v < 38:
                    balances[v] += 1
                if v == 11:
                    credits += 1
                    page.append(251)
                if u == 11:
                    page.append(248 + d)
                    if v == 18:
                        reports.append((issues, credits))
        lane = 1 - lane
    if cycle:
        assert repeat
    return read_window({"11": page.hex()}, reports)


def walk(h, u):
    """One surplus, clearing separately each time."""
    h = h.copy()
    while True:
        d = h[u]
        h[u] = (d + 1) % 3
        v = D[u][d]
        if v == 38:
            return h, 1 - u % 2
        u = v


def prepare(h, first, p):
    for u in p:
        h, first = walk(h, u)
    return h, first


def split(slots, h0, first):
    # Before the last batch, complete preparatory clearances commute for
    # the next doors. Try both possible next sides, including unreachable ones.
    for p in P:
        h, t = prepare(h0, first, p)
        g, lane, _ = X["replay"](h, slots, PRIMER, t)
        assert rate(*project(g, lane)) == len(target(p))
        for a, b in product(range(5), range(18)):
            if (a, b) == (4, 17):
                continue
            f, k = prepare(h, t, [0] * a + [1] * b)
            for turn in (k, 1 - k):
                end, last, _ = X["replay"](
                    f, slots, [0] * (4 - a) + [1] * (17 - b), turn
                )
                assert end == g and last == lane
    print(
        "All 88 two-batch splits on all seven starts. All 89 last batches on either side."
    )


def pilot(h0, first):
    # Search 972 sequential preparations on the first clock window.
    # Projected reserves always have enough for that window.
    found = []
    start = sorted(
        ((len(target(p)), prepare(h0, first, p)) for p in P), key=lambda z: -z[0]
    )
    for i in range(6):
        trial = start
        for j in range(162):
            if all(rate(*project(h, t)) == q for q, (h, t) in trial):
                found.append((i, j))
            trial = [(q, walk(h, 1)) for q, (h, t) in trial]
        start = [(q, walk(h, 0)) for q, (h, t) in start]
    assert found == [(4, 17)]
    print("Pilot winners", found)


def survey(slots, h0, first):
    totals = Counter()
    prices = {}
    projection = {}
    for p in [()] + [(u,) for u in V] + list(product(V, repeat=2)):
        h, t = prepare(h0, first, p)
        key = tuple(h)
        if key not in prices:
            prices[key] = F["price"](h)
        q = prices[key]
        f, lane, _ = X["replay"](h, slots, PRIMER, t)
        if (key, lane) not in projection:
            projection[key, lane] = rate(*project(f, lane))
        observed = projection[key, lane]
        totals[q, observed] += 1
        if p in ((5,), (7,), (8, 14), (29, 30), (30, 29), (29, 29), (30, 30)):
            print("Control", p, "saving", q, "rate", observed)
    keys = (0, 1, 2, None)
    table = [[totals[s, v] for v in keys] for s in keys]
    assert table == [
        [307, 199, 0, 79],
        [201, 198, 0, 38],
        [16, 46, 4, 2],
        [193, 138, 2, 60],
    ]
    print("Ordered starts by saving and observed rate", table)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    slots, h0, first = audit()
    pilot(h0, first)
    split(slots, h0, first)
    survey(slots, h0, first)
