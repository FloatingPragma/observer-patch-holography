"""Read 27, 12, 25 on q97 B. Test three-clock calibration and its free offset."""

from collections import defaultdict
from fractions import Fraction as Q
from gzip import decompress
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE.parents[2] / "openRSI/switch/returns.py"))
# Books X, Y, Z. Positive names mean receipts, negative names issues.
LINKS = ((0, 1, 12, 27), (1, 0, 27, 12), (1, 2, 25, 12), (2, 1, 12, 25))


def positions(book, signed):
    return [i for i, (_, p) in enumerate(book) if p == signed]


def read():
    x, y = R["records"]()
    rows = R["match"]((x, y))
    terms = R["check_table"]((x, y), rows)
    raw = json.loads(decompress((HERE / "source.json.gz").read_bytes()))[R["M"]["B"]]
    roster = {int(k): v for k, v in raw["roster"].items()}
    credit = raw["start"]["25"][0]
    z = []
    tape = bytes.fromhex(raw["collar"]["words"]["25"])
    for inc, u in R["M"]["answer"](25, tape, roster):
        assert u > 0
        credit += inc
        z.append((credit, u if inc else -u))
    books = x, y, z
    flights = []
    for a, b, v, u in LINKS:
        flights.append(
            dict(zip(positions(books[a], -v), positions(books[b], u), strict=True))
        )
    assert list(map(len, books)) == [215, 215, 173]
    assert list(map(len, flights)) == [37, 37, 37, 30]
    outward, backward = flights[2:]
    nested = {}
    table = []
    for m in (11, 17, *terms):
        h, i, j, k, t, end = rows[m]
        launch = next(s for s in outward if s > j)
        first = outward[launch]
        reply = next(s for s in backward if s > first)
        back = backward[reply]
        last = max(s for s in range(reply) if z[s][1] > 0)
        nested[m] = launch, first, last, reply, back
        if m in terms:
            assert back == k and j < launch < k
        else:
            assert x[h:i] == [(x[h][0], 46)] and j < launch < t < back
        table.append(
            (
                x[h][0],
                y[j][0],
                z[first][0],
                z[last][0],
                y[back][0],
                tuple(p for _, p in y[j:launch]),
                tuple(p for _, p in z[last:reply]),
            )
        )
    a, b, c, d = (27, -5), (27,), (12, -42), (42,)
    assert table == [
        (133, 184, 126, 126, 186, a, c),
        (149, 200, 138, 138, 202, a, c),
        (176, 226, 159, 159, 228, a, c),
        (194, 244, 174, 175, 245, a, d),
        (198, 247, 177, 177, 248, b, c),
        (201, 250, 179, 181, 251, b, d),
        (203, 253, 182, 183, 254, b, d),
        (206, 256, 185, 186, 257, b, d),
    ]
    for m, xp, zp in [
        (35, (46, -12, -44, 12), (12, -42, 10, 42, -12)),
        (36, (46, -12, 12), (12, -42, 42, -12)),
    ]:
        h, i, j, k, t, end = rows[m]
        _, first, _, reply, _ = nested[m]
        assert tuple(p for _, p in x[h : end + 1]) == xp
        assert tuple(p for _, p in y[j : t + 1]) == (27, -25, 25, -27)
        assert tuple(p for _, p in z[first : reply + 1]) == zp
    return books, flights, rows, terms, nested


def estimate(x, y184, y186, y200, z, terms):
    """Only early Y readings. X,Z keyed by receipt. No issue dates."""
    sx = x[149] - x[133]
    sy = Q(sx, y200 - y184)
    sz = Q(sx, z[138] - z[126])
    assert sx > 0 and sy > 0 and sz > 0
    # R's receipt indices come from the 27 controls and target returns.
    spans = {
        22: (162, 163),
        23: (165, 166),
        27: (176, 177),
        28: (179, 180),
        29: (182, 183),
        32: (191, 192),
        33: (194, 196),
        34: (198, 199),
        35: (201, 202),
        36: (203, 204),
        37: (206, 207),
    }
    bills = {m: x[t] - x[s] for m, (s, t) in spans.items()}
    r = {m: sum(v * bills[i] for i, v in form.items()) for m, form in terms.items()}
    anchor = y186 - y184
    offset = r[27] - sy * anchor
    prediction = {m: (value - offset) / sy for m, value in r.items()}
    contrasts = (r[35] - r[36], r[37] - r[36], r[33] - r[36] - r[27] + r[34])
    w = sz * (z[183] - z[182])
    residuals = tuple(
        d - sz * (z[t] - z[s]) + w
        for d, (s, t) in zip(
            contrasts, ((179, 181), (185, 186), (174, 175)), strict=True
        )
    )
    return sy, sz, offset, prediction, residuals


def controls(data, shift, shape):
    """An artificial timing of the three books. Event variables are comparison dates."""
    books, flights, rows, terms, nested = data
    edges = []

    def fix(u, v, d):
        edges.extend([(u, v, d), (v, u, -d)])

    # Times scale by four. A one-unit change leaves strict order.
    for s, book in enumerate(books):
        for j in range(len(book) - 1):
            edges.append(((s, j), (s, j + 1), 4 - shift))
    for (s, t, _, _), link, d in zip(LINKS, flights, (80, 80, 20, 20), strict=True):
        for i, j in link.items():
            fix((s, i), (t, j), d)
    x, y, _ = books
    for m, (h, i, j, k, t, _) in rows.items():
        fix((0, h), (0, i), 4 * (4 + 3 * (i - h - 1) + 2 * (x[h][1] == 44)))
        fix((1, k), (1, t), 4 * (5 + 2 * (t - k - 1)) + (12 - shift) * (y[k][1] == 25))
    for m, (launch, first, last, reply, _) in nested.items():
        j = rows[m][2]
        fix((1, j), (1, launch), 12 * (launch - j) + shift)
        fix((2, last), (2, reply), 20 if last == first else 12)
        if first != last:
            fix((2, first), (2, last), 4 * shape[m])
    return edges


def realize(data, shape):
    edges = controls(data, 0, shape)
    d = defaultdict(int)
    for _ in range(sum(map(len, data[0]))):
        if all(d[v] >= d[u] + gap for u, v, gap in edges):
            break
        for u, v, gap in edges:
            d[v] = max(d[v], d[u] + gap)
    assert all(d[v] >= d[u] + gap for u, v, gap in edges)
    return d


def check():
    data = read()
    books, _, rows, terms, _ = data
    # Negative control, one unit per receipt, compare in X units.
    raw = [{c: c for c, p in book if p > 0} for book in books]
    result = estimate(raw[0], 184, 186, 200, raw[2], terms)
    assert result[:3] == (1, Q(4, 3), -1) and result[-1] == (Q(-4, 3), 0, 1)
    print(
        "Uniform receipts, inferred overhead and three residuals", result[2], result[-1]
    )
    for shape in ({33: 3, 35: 7, 36: 5, 37: 4}, {33: 4, 35: 4, 36: 4, 37: 4}):
        d = realize(data, shape)
        for shift in (0, 1):
            changed = d.copy()
            # Translate Z's comparison dates, and both ends of every Y-Z exchange.
            for j in range(len(books[2])):
                changed[2, j] += shift
            for j in positions(books[1], 25) + positions(books[1], -25):
                changed[1, j] += shift
            assert all(
                changed[v] >= changed[u] + gap
                for u, v, gap in controls(data, shift, shape)
            )
            # Different clock origins and units for the observers.
            x, y, z = [
                {
                    c: scale * (changed[s, j] - shift * (s == 2)) + zero
                    for j, (c, p) in enumerate(books[s])
                    if p > 0
                }
                for s, (scale, zero) in enumerate(((2, 105), (3, -71), (5, 409)))
            ]
            sy, sz, c, pred, res = estimate(x, y[184], y[186], y[200], z, terms)
            assert sy == Q(2, 3) and sz == Q(2, 5) and c == 2 * (208 - shift)
            assert res == (0, 0, 0)
            assert y[202] - y[200] == y[186] - y[184] == 3 * (84 + shift)
            for m in terms:
                _, _, j, k, _, _ = rows[m]
                assert pred[m] == y[books[1][k][0]] - y[books[1][j][0]]
            print(
                "Z translation",
                shift,
                "predicted and verified in Y units",
                list(map(int, pred.values())),
            )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
