"""One circulation and three issues at 12. All artificial times are controls."""

from collections import Counter, defaultdict, deque
from fractions import Fraction as F
from gzip import decompress
from itertools import pairwise
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
T = run_path(str(HERE / "returns.py"))
R, M = T["R"], T["M"]
X, Y, Z = 27, 12, 25
PATH = (X, 44, 67, 42, Z)
# Map the outward X ordinal to the outward Z ordinal on the selected Y intervals.
LAUNCH = {27: 21, 33: 26, 34: 27, 35: 28, 36: 29, 37: 30}


def records():
    a, b = T["records"]()
    rows = T["match"]((a, b))
    forms = T["check_table"]((a, b), rows)
    row = json.loads(decompress((R["SOURCE"] / "source.json.gz").read_bytes()))[M["B"]]
    roster = {int(u): v for u, v in row["roster"].items()}
    books = {}
    for u in (*PATH, Y):
        w = bytes.fromhex(row["collar"]["words"][str(u)])
        t = row["start"][str(u)][0]
        book = []
        assert all(roster[u][side][slot] != 0 for side in (0, 1) for slot in range(3))
        for inc, peer in M["answer"](u, w, roster):
            t += inc
            book.append((t, peer if inc else -peer))
        books[u] = book
    assert (books[X], books[Y]) == (a, b)
    assert sum(map(len, books.values())) == 1060
    # Shortest distance in the mutual contact graph avoiding 12.
    dist = {X: 0}
    todo = deque([X])
    while todo:
        u = todo.popleft()
        for v in set(roster[u][0]) & set(roster[u][1]):
            if (
                v != Y
                and v in roster
                and v not in dist
                and u in roster[v][0]
                and u in roster[v][1]
            ):
                dist[v] = dist[u] + 1
                todo.append(v)
    assert dist[Z] == 4
    links = {}
    for i, j in pairwise(PATH + (Y, X)):
        for u, v in ((i, j), (j, i)):
            send = [(u, k) for k, (_, p) in enumerate(books[u]) if p == -v]
            receive = [(v, k) for k, (_, p) in enumerate(books[v]) if p == u]
            links[u, v] = tuple(zip(send, receive, strict=True))
    assert [len(c) for c in links.values()] == [
        37,
        30,
        30,
        23,
        24,
        24,
        24,
        30,
        30,
        37,
        37,
        37,
    ]
    assert set(forms) == set(LAUNCH)
    for n, credit in zip(LAUNCH, (159, 175, 177, 181, 183, 186), strict=True):
        _, i, j, k, _, _ = rows[n]
        assert links[X, Y][n - 1] == ((X, i), (Y, j))
        (_, at), arrival = links[Z, Y][LAUNCH[n] - 1]
        assert books[Z][at] == (credit, -Y) and arrival == (Y, k)
    return books, links, rows, forms


def check_marks(books, links):
    def part(u, p, q):
        return tuple(v for _, v in books[u][p + 1 : q + 1])

    one, two, three = links[X, 44][:3]
    assert [books[u][k][0] for a in (one, two, three) for u, k in a] == [
        104,
        70,
        107,
        71,
        110,
        73,
    ]
    for i, j in ((one, two), (two, three)):
        assert part(X, i[0][1], j[0][1]) == (-46, 12, 44, 46, -12, -44)
    short = (-67, -69, -27, 27)
    assert part(44, one[1][1], two[1][1]) == short
    assert part(44, two[1][1], three[1][1]) == (69,) + short
    for source, start, end in ((Z, 103, 155), (X, 104, 156)):
        (_, i), (_, j) = links[source, Y][0]
        assert books[source][i] == (start, -Y) and books[Y][j] == (end, source)
    for r, s, x, y, z in (
        (11, 10, 133, 184, 126),
        (17, 14, 149, 200, 138),
        (27, 21, 176, 226, 159),
    ):
        a, first = links[X, Y][r - 1]
        send, at_z = links[Y, Z][r - 1]
        reply, end = links[Z, Y][s - 1]
        assert [books[u][k][0] for u, k in (a, first, send, at_z, reply, end)] == [
            x,
            y,
            y,
            z,
            z,
            y + 2,
        ]
        assert part(Y, first[1], send[1]) == (-5, -Z)
        assert part(Z, at_z[1], reply[1]) == (-42, -Y)
        if r != 27:
            to_x, back = links[Y, X][r - 1]
            assert to_x == (Y, send[1] + 1) and books[X][back[1]][0] == x + 1


def synthetic(books, links, rows):
    """Satisfy both strict book order and fixed travel and handling constraints."""
    edges = defaultdict(list)

    def force(a, b, d):
        edges[a].append((b, d))
        edges[b].append((a, -d))

    for u, book in books.items():
        for k in range(len(book) - 1):
            edges[u, k].append(((u, k + 1), 3))
    for pairs in links.values():
        for a, b in pairs:
            force(a, b, 300)
    for n, (h, i, _, k, t, _) in rows.items():
        if n >= 22:
            force((X, h), (X, i), 25 + 15 * (i - h - 1) + 5 * (books[X][h][1] == 44))
            force((Y, k), (Y, t), 22 + 15 * (t - k - 1) + 3 * (books[Y][k][1] == 25))
    for n in (11, 17, 27):
        launch, arrive = links[Y, Z][n - 1]
        force((Y, launch[1] - 2), launch, 32)
        force(arrive, (Z, arrive[1] + 2), 35)
    dates = defaultdict(int)
    queue = deque(edges)
    live = set(queue)
    counts = Counter()
    while queue:
        u = queue.popleft()
        live.remove(u)
        for v, d in edges[u]:
            if dates[v] < dates[u] + d:
                dates[v] = dates[u] + d
                if v not in live:
                    queue.append(v)
                    live.add(v)
                    counts[v] += 1
                    assert counts[v] <= 1060
    assert all(dates[v] >= dates[u] + d for u, out in edges.items() for v, d in out)
    return dict(dates)


def selected(links, rows):
    # No reading of any date at 12 except the three issues.
    keys = set()
    for u, v in pairwise(PATH):
        for pair in (*links[u, v][:2], links[v, u][0]):
            keys.update(pair)
    for n in (11, 17):
        keys.update(links[Y, X][n - 1])
    keys.update(links[Y, Z][10])
    keys.update(
        (links[X, Y][10][0], links[Z, Y][9][0], links[X, Y][0][0], links[Z, Y][0][0])
    )
    for n, (h, _, _, _, _, e) in rows.items():
        if n in (22, 23, 27, 28, 29, 32, 33, 34, 35, 36, 37):
            keys.update(((X, h), (X, e)))
    for n, m in LAUNCH.items():
        keys.update((links[X, Y][n - 1][0], links[Z, Y][m - 1][0]))
    assert len([key for key in keys if key[0] == Y]) == 3
    return keys


def infer(local, links, rows, forms):
    scale = {X: F(1)}

    def transfer(u, v, pair, other):
        (a, b), (c, d) = pair, other
        assert c[0] == a[0] == u and d[0] == b[0] == v
        return F(local[c] - local[a], local[d] - local[b])

    for u, v in pairwise(PATH):
        scale[v] = scale[u] * transfer(u, v, *links[u, v][:2])

    assert min(scale.values()) > 0

    def date(key):
        return local[key] * scale[key[0]]

    def flight(pair):
        a, b = pair
        return date(b) - date(a)

    loop = sum(
        flight(links[u, v][0]) - flight(links[v, u][0]) for u, v in pairwise(PATH)
    )
    a = links[X, Y][10][0]
    b = links[Z, Y][9][0]
    to_z, v = links[Y, Z][10]
    to_x, u = links[Y, X][10]
    # Work solely from exterior readings and Y order until here.
    if to_z not in local:
        bounds = {}
        for n, m in LAUNCH.items():
            diff = date(links[Z, Y][m - 1][0]) - date(links[X, Y][n - 1][0])
            lo = diff + date(v) - date(u) - loop
            hi = diff + date(links[X, Y][0][0]) - date(links[Z, Y][0][0])
            bounds[n] = (lo, hi)
        return bounds
    scale[Y] = 1 / transfer(Y, X, links[Y, X][10], links[Y, X][16])
    gap = date(to_x) - date(to_z)
    span = date(b) - date(a) + date(v) - date(u) + gap - loop

    def interval(n):
        h, _, _, _, _, end = rows[n]
        return date((X, end)) - date((X, h))

    totals = {
        n: sum(sign * interval(m) for m, sign in form.items())
        for n, form in forms.items()
    }
    from_returns = {n: span + value - totals[27] for n, value in totals.items()}
    direct = {
        n: date(links[Z, Y][m - 1][0])
        - date(links[X, Y][n - 1][0])
        + date(v)
        - date(u)
        + gap
        - loop
        for n, m in LAUNCH.items()
    }
    independent = date(u) - date(a) + date(b) - date(v) - gap
    return direct, from_returns, independent


def audit(books, links, rows, forms, dates, asymmetry=0, extra=0):
    for u, book in books.items():
        assert all(dates[u, k] < dates[u, k + 1] for k in range(len(book) - 1))
    lengths = {}
    for edge, pairs in links.items():
        (duration,) = {dates[b] - dates[a] for a, b in pairs}
        assert duration > 0
        lengths[edge] = duration
    assert (
        sum(lengths[v, u] - lengths[u, v] for u, v in pairwise(PATH + (Y, X)))
        == asymmetry
    )
    keys = selected(links, rows)
    # Change both origins and units independently, retaining X's unit.
    local = {(u, k): dates[u, k] * (1 if u == X else u + 1) + u**3 for u, k in keys}
    predicted, from_returns, independent = infer(local, links, rows, forms)
    residue = lengths[Y, Z] + lengths[Z, Y] - lengths[Y, X] - lengths[X, Y]
    assert independent + residue == dates[links[Z, Y][9][1]] - dates[links[X, Y][10][1]]
    assert from_returns == predicted | {37: predicted[37] + extra}
    actual = {n: dates[Y, rows[n][3]] - dates[Y, rows[n][2]] for n in forms}
    assert all(predicted[n] == actual[n] + asymmetry for n in forms)
    return actual, local


def main():
    books, links, rows, forms = records()
    check_marks(books, links)
    dates = synthetic(books, links, rows)
    targets, reference = audit(books, links, rows, forms, dates)
    assert list(targets.values()) == [667, 612, 609, 1215, 1212, 1212]
    exterior = {key: v for key, v in reference.items() if key[0] != Y}
    bounds = infer(exterior, links, rows, forms)
    assert bounds == {n: (d - 3, d + 3) for n, d in targets.items()}
    # At either limit all orders remain weak. Every intermediate displacement
    # restores strictness by interpolation with the original dates.
    for delta in (-3, 3):
        shifted = dates.copy()
        for k, (_, peer) in enumerate(books[Y]):
            if abs(peer) == Z:
                shifted[Y, k] += delta if peer == Z else -delta
        assert all(shifted[Y, k] <= shifted[Y, k + 1] for k in range(len(books[Y]) - 1))
        assert any(shifted[Y, k] == shifted[Y, k + 1] for k in range(len(books[Y]) - 1))
        for edge, pairs in links.items():
            for a, b in pairs:
                assert shifted[b] - shifted[a] == 300 + delta * int(set(edge) == {Y, Z})
        for n, d in targets.items():
            assert shifted[Y, rows[n][3]] - shifted[Y, rows[n][2]] == d + delta
    # A response change outside the calibration rounds leaves the outgoing
    # launches fixed, but breaks one comparison with the return estimate.
    altered = dates.copy()
    t, e = rows[37][-2:]
    altered[Y, t] += 1
    altered[X, e] += 1
    same, _ = audit(books, links, rows, forms, altered, extra=1)
    assert same == targets
    # Offset directional changes on two different edges, keeping net asymmetry zero.
    balanced = dates.copy()
    for _, key in links[Z, Y]:
        balanced[key] += 1
    for _, key in links[42, Z]:
        balanced[key] -= 1
    shifted_targets, _ = audit(books, links, rows, forms, balanced)
    assert all(shifted_targets[n] == targets[n] + 1 for n in forms)
    for control in ("gap", "direction", "bypass"):
        modified = dates.copy()
        for u, k in dates:
            if u == Y and books[u][k][1] == Z:
                modified[u, k] += 1 if control != "bypass" else 2
            elif control == "gap" and u == Y and books[u][k][1] == -Z:
                modified[u, k] -= 1
            elif control == "bypass" and u == Z:
                modified[u, k] += 1
        true, visible = audit(
            books,
            links,
            rows,
            forms,
            modified,
            -1 if control == "direction" else -2 if control == "bypass" else 0,
        )
        assert all(
            true[n] == targets[n] + (2 if control == "bypass" else 1) for n in forms
        )
        changed = {key for key in visible if visible[key] != reference[key]}
        if control == "gap":
            assert changed == {links[Y, Z][10][0]}
        elif control == "direction":
            assert not changed
        else:
            assert {u for u, _ in changed} == {Z}
            assert len({visible[k] - reference[k] for k in changed}) == 1
        print(control, "test passed")
    print("Six books, 1060 entries. Synthetic intervals", list(targets.values()))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
