"""Read the local work bills and test alternate and completely cleared circuits."""

from collections import Counter
from fractions import Fraction
from itertools import pairwise
from pathlib import Path
import gzip
import json

HERE = Path(__file__).resolve().parent
CENTRE = (1631, 1626, 1611, 1614, 1613, 1624)


def edge_sum(face, flights):
    """Net paid current in the positive direction of this face."""
    count = Counter((t[0], t[1]) for t in flights)
    return sum(count[u, v] - count[v, u] for u, v in pairwise((*face, face[0])))


def diff(a, b):
    return [x - y for x, y in zip(a, b, strict=True)]


def verify():
    archive = json.loads(gzip.decompress((HERE / "books.json.gz").read_bytes()))
    shots = archive["shots"]
    chart = {int(u): v for u, v in archive["roster"].items()}
    front = json.loads(
        gzip.decompress((HERE.parents[4] / "books.json.gz").read_bytes())
    )
    assert all(front["charts"][str(u)] == entries for u, entries in chart.items())
    faces = [CENTRE]
    for u, v in pairwise((*CENTRE, CENTRE[0])):
        path = [v, u]
        while len(path) < 7:
            order = chart[path[-1]][0]
            path.append(order[(order.index(path[-2]) + 1) % 3])
        assert path[-1] == path[0] and len(set(path)) == 6
        faces.append(tuple(path[:-1]))
    panel = sorted(set().union(*faces))
    assert len(panel) == 24

    def decode(t, credits, debits):
        u, v, a, b, d, c = t
        assert (chart[u][0][a % 8], chart[v][1][b % 8 - 3]) == (v, u)
        assert a % 8 < 3 <= b % 8 < 6 and a // 8 == b // 8
        assert d == debits[u] + 1 and c == credits[v] + 1
        debits[u], credits[v] = d, c

    def score(cut, flight):
        assert {int(u) for u in cut} == set(panel)
        prices = {}
        for parity in (0, 1):
            credits, debits = Counter(), Counter()
            for t in flight:
                decode(t, credits, debits)
            for u in panel:
                if u % 2 != parity:
                    continue
                paid = cut[str(u)]
                assert len(paid) == 6
                grants, payees = 0, []
                for missing, t in paid:
                    who, where = map(int, t[:2])
                    decode([who, where, *t[2:]], credits, debits)
                    assert who == u and where % 2 != parity and 0 <= missing <= 2
                    grants += missing
                    payees.append(where)
                    if len(payees) >= 4:
                        assert missing == 1
                        prices[u, where] = grants
                assert payees[:3] == payees[3:] and set(payees[:3]) == set(chart[u][0])
        return [
            sum(
                prices[u, face[i - 1]] - prices[u, face[(i + 1) % 6]]
                for i, u in enumerate(face)
            )
            for face in faces
        ]

    costs = {}
    for mode, shot in shots.items():
        flight = shot["flight"]
        costs[mode] = diff(score(shot["after"], flight), score(shot["before"], []))
        assert costs[mode] == [-3 * edge_sum(f, flight) for f in faces]
    matrix = []
    for i, f in enumerate(faces):
        for sign in "+-":
            mode = f"face{i}{sign}"
            route = [t[:2] for t in shots[mode]["flight"]]
            path = f if sign == "+" else (f[0], *f[:0:-1])
            assert route == [list(a) for a in pairwise((*path, path[0]))]
        assert costs[f"face{i}-"] == [-q for q in costs[f"face{i}+"]]
        matrix.append(costs[f"face{i}+"])
    assert matrix == [list(row) for row in zip(*matrix)]
    assert matrix[0] == [-18, 3, 3, 3, 3, 3, 3]
    for i, row in enumerate(matrix):
        assert row[i] == -18
        assert sorted(row[:i] + row[i + 1 :]) == (
            [3] * 6 if i == 0 else [0] * 3 + [3] * 3
        )
    # An independent composite drive traverses ten outside edges and omits the shared edge.
    for sign, sense in (("+", 1), ("-", -1)):
        shot = shots[f"pair{sign}"]["flight"]
        assert len(shot) == len({t[0] for t in shot}) == 10
        assert all(set(t[:2]) != set(CENTRE[:2]) for t in shot)
        assert costs[f"pair{sign}"] == [sense * (a + b) for a, b in zip(*matrix[:2])]
    assert (
        costs["dark"] == costs["echo"] == [0] * 7 and len(shots["echo"]["flight"]) == 6
    )

    # Signs are chosen at preparation. The free service decides what happens after the return.
    direct = shots["direct"]["flight"]
    assert len(direct) == 1 and direct[0][:2] == [1631, 1628]
    cleared = {}
    for mode, laps in (("settle+", ["face0+"]), ("settle-", ["face0-", "face0+"])):
        shot = shots[mode]
        flight = shot["flight"]
        expected = [t[:2] for lap in laps for t in shots[lap]["flight"]]
        assert [t[:2] for t in flight] == [*expected, [1631, 1628]]
        assert len(shot["returns"]) == len(laps)
        for k, cut in enumerate(shot["returns"], 1):
            offset = diff(score(cut, flight[: 6 * k]), score(shot["before"], []))
            assert offset == [sum(costs[q][i] for q in laps[:k]) for i in range(7)]
        # Catcher's full compact science journal consists of the same one paid receipt.
        assert [t[3] for t in flight if t[1] == 1628] == [direct[0][3]]
        cleared[mode] = diff(costs[mode], costs["direct"])
    assert cleared == {"settle+": matrix[0], "settle-": [0] * 7}

    catcher = shots["direct"]["catch"]
    assert catcher == shots["settle+"]["catch"] == shots["settle-"]["catch"]
    assert len(catcher["book"]) == 2 and [e["kind"] for e in catcher["book"]] == [
        "opening",
        "credit",
    ]
    assert catcher["packet"] == [[0] * 2, [0] * 10]
    assert shots["other"]["flight"][0][:2] == [1619, 1628]
    other_book = shots["other"]["catch"]["book"]
    assert (
        other_book[0] == catcher["book"][0]
        and other_book[1]["peer"] != catcher["book"][1]["peer"]
    )

    # Positive definite: eliminate on the independently read matrix in rational arithmetic.
    m = [[Fraction(-v, 3) for v in row] for row in matrix]
    for k in range(7):
        assert m[k][k] > 0
        for i in range(k + 1, 7):
            factor = m[i][k] / m[k][k]
            for j in range(k, 7):
                m[i][j] -= factor * m[k][j]
    print(
        "All 49 exchanges verified in both orientations; central work changes:",
        matrix[0],
    )
    print(
        "Ten-payment outer circuit:",
        costs["pair+"],
        "against its negative on reversal.",
    )
    print(
        "Compared with direct escape: positive circuit",
        cleared["settle+"],
        "after 7 payments; negative circuit",
        cleared["settle-"],
        "after 13.",
    )
    return matrix, cleared


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    verify()
