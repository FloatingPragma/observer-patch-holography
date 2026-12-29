"""Independently match the two ends of every payment and the separate admissions."""

from collections import Counter
from fractions import Fraction as Q
from graphlib import TopologicalSorter
import gzip
import json
from math import sqrt
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent


def load(filename):
    with gzip.open(HERE / filename, "rt") as source:
        return json.load(source)


def histories(row):
    """Enumerate funding assignments including collisions with ambiguous identities."""
    long = row["long"]
    a, b = long[0], long[-1]
    events, before, ends = {}, {}, {}
    local = {}
    for site, raw in row["pages"].items():
        u = int(site)
        seen = Counter()
        local[u] = []
        for i, word in enumerate(bytes.fromhex(raw), 1):
            assert 0 <= word < 6
            recv = word >= 3
            v = row["priority"][site][word - 3] if recv else row["near"][site][word]
            seen[recv, v] += 1
            edge = (v, u) if recv else (u, v)
            ticket = (*edge, seen[recv, v])
            key = (u, i)
            assert (recv, ticket) not in ends
            ends[recv, ticket] = key
            events[key] = (recv, ticket)
            before[key] = [(u, i - 1)] if i > 1 else []
            local[u].append((recv, v))
    assert {t for r, t in ends if r} == {t for r, t in ends if not r}
    for (recv, ticket), key in ends.items():
        if recv:
            before[key].append(ends[False, ticket])
    add = {}
    if row["second"]:
        add[a, 2] = ("short", a)
        assert local[a][:2] == [(False, long[1]), (False, b)]
    if row["trigger"]:
        u, n, index = row["trigger"]
        assert index == 4 and local[b][:4] == [
            (True, a),
            (False, a),
            (True, long[-2]),
            (False, long[-2]),
        ]
        add[u, n + 1] = ("probe", u)
        if u != b:
            before[u, n + 1].append((b, index))
    states = [({"long": a}, {"long": [a]})]
    for key in TopologicalSorter(before).static_order():
        u = key[0]
        recv, ticket = events[key]
        source, dest = (ticket, u) if recv else (u, ticket)
        following = []
        for places, paths in states:
            if key in add:
                name, home = add[key]
                places = places | {name: home}
                paths = paths | {name: [home]}
            candidates = [k for k, at in places.items() if at == source]
            assert candidates
            for name in candidates:
                new = paths | {name: [*paths[name], u]} if recv else paths
                following.append((places | {name: dest}, new))
        states = following
    return local, [paths for places, paths in states]


def check_flights():
    rows = load("books.json.gz")
    modes = ("joint", "parked", "single", "crossed", "third", "local")
    assert set(rows) == {
        f"{lane}/{arm}/{mode}/{order}"
        for lane in (0, 1)
        for arm in range(3)
        for mode in modes
        for order in (0, 1)
    }
    independent = 0
    ambiguous = 0
    for key, row in rows.items():
        lane, arm, mode, priority = key.split("/")
        line = row["long"]
        a, b, used, side = line[0], line[-1], line[-2], row["side"]
        words, paths = histories(row)
        joint_key = f"{lane}/{arm}/joint/{priority}"
        joint, _ = histories(rows[joint_key])
        if mode in ("joint", "parked", "third", "local", "single"):
            assert len(paths) == 1
        if mode == "crossed":
            ambiguous += int(len(paths) > 1)
            assert not any(p["short"][:3] == [a, b, a] for p in paths)
            continue
        path = paths[0]
        if mode == "single":
            assert path["long"][:13] == line + [a] + list(reversed(line))
            assert words[b][:4] == [(True, used), (False, a), (True, a), (False, used)]
            continue
        assert words[a][:4] == joint[a][:4] and words[b][:2] == joint[b][:2]
        assert path["short"][:3] == [a, b, a]
        if mode == "parked":
            assert path["long"] == line[:2]
            assert len(words[b]) == 2
            continue
        assert path["long"][:11] == line + list(reversed(line[:-1]))
        assert words[b][:4] == [(True, a), (False, a), (True, used), (False, used)]
        if mode == "third":
            assert row["trigger"] == [side, 0, 4] and path["probe"][:3] == [
                side,
                b,
                side,
            ]
            assert words[b] == [*joint[b], (True, side), (False, side)]
            assert words[a][:5] == joint[a][:5]
            assert Counter(v for recv, v in words[b] if recv) == Counter(
                row["near"][str(b)]
            )
            assert Counter(v for recv, v in words[b] if not recv) == Counter(
                row["near"][str(b)]
            )
            independent += 1
        if mode == "local":
            assert row["trigger"] == [b, 4, 4] and path["probe"][:3] == [b, side, b]
            assert words[b][4] == (False, side)
    assert len(rows) == 72 and independent == 12
    print(
        f"{independent} three-source reflections. {ambiguous} crossed-arm shots have ambiguous funding histories."
    )
    return rows


def check_rulers(flights):
    rows = load("ruler.json.gz")
    response = run_path(str(HERE.parents[1] / "incoming/common_ruler/read.py"))[
        "responses"
    ]
    expected = [[473, 167, 176], [167, 473, 176], [176, 176, 464]]
    deviations = []
    for key, panel in rows.items():
        flight = flights[key]
        assert set(panel) == {"open", "close"}
        for stage, row in panel.items():
            a, b, t, c = row["ends"]
            assert (a, b, t, c) == (
                flight["long"][0],
                flight["long"][-1],
                flight["long"][-2],
                flight["side"],
            )
            if key.split("/")[2] == "third":
                assert row["stock"][str(b)] == 1
                assert row["hand"][str(b)] == flight["near"][str(b)].index(a)
                assert row["bids"] == panel["open"]["bids"]
                for dose, bid in enumerate(row["bids"]):
                    paid = [
                        flight["near"][str(b)][w] for w in bytes.fromhex(bid[str(b)])
                    ]
                    assert paid == [a, t, c][:dose]
                    for u in (a, t, c):
                        receipts = bytes.fromhex(bid[str(u)])
                        assert len(receipts) == int(u in paid)
                        for w in receipts:
                            assert 3 <= w < 6 and flight["priority"][str(u)][w - 3] == b
            for idx, h in enumerate(response(row)):

                def squared(u, v):
                    return h[u, u] + h[v, v] - h[u, v] - h[v, u]

                g = [
                    [
                        (squared(b, i) + squared(b, j) - squared(i, j)) / 2
                        for j in (a, t, c)
                    ]
                    for i in (a, t, c)
                ]
                if idx:
                    assert g == [[Q(n, 816) for n in r] for r in expected]
                else:
                    deviations.append(
                        max(
                            abs(g[i][j] - Q(expected[i][j], 816))
                            for i in range(3)
                            for j in range(3)
                        )
                    )
                det = (
                    g[0][0] * (g[1][1] * g[2][2] - g[1][2] ** 2)
                    - g[0][1] * (g[0][1] * g[2][2] - g[1][2] * g[0][2])
                    + g[0][2] * (g[0][1] * g[1][2] - g[1][1] * g[0][2])
                )
                assert min(g[0]) > 0 and det > 0
                for k in range(3):
                    i, j = [i for i in range(3) if i != k]
                    fraction = det / (g[k][k] * (g[i][i] * g[j][j] - g[i][j] ** 2))
                    if idx:
                        assert fraction == (Q(29376, 36421) if k < 2 else Q(459, 580))
                    else:
                        assert fraction > Q(77, 100)
    assert len(rows) == 18
    gain = 4 * sqrt(Q(473, 816) * Q(29376, 36421))
    print(
        f"36 paid ruler panels. All finite Gram entries within {float(max(deviations)):.6f} of the calibrated limit. Target projection {sqrt(Q(29376, 36421)):.8f}; coasting mass bound coefficient {gain:.8f}."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    check_rulers(check_flights())
