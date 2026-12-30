"""Reconstruct the free tracer, local door assays and work rulers from receipts."""

from collections import Counter
from fractions import Fraction as Q
from itertools import combinations
from math import degrees, acos, sqrt
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
PREV = run_path(str(HERE.parent / "read.py"))
P = PREV["P"]
load, signed = P["load"], P["signed"]


def free_path(tapes, emitter=1947):
    logs, parents = signed(tapes, False)
    visits = Counter()
    path = [emitter]
    while visits[path[-1]] < len(logs[path[-1]]):
        u = path[-1]
        index = visits[u]
        side, v, tag = logs[u][index]
        assert (side, tag) == ("out", 0)
        visits[u] += 1
        landing = visits[v]
        assert parents[v, landing] == (u, index)
        assert logs[v][landing] == ("in", u, 0)
        visits[v] += 1
        path.append(v)
    assert all(len(log) == visits[h] for h, log in logs.items())
    return path


def first_door(bids, site):
    lanes = []
    for row in bids:
        logs, _ = signed(row, False)
        lanes.append([(h, v) for h, pg in logs.items() for s, v, _ in pg if s == "out"])
    assert lanes[0] == [] and len(lanes[1]) == 1 and lanes[2] == lanes[1]
    origin, destination = lanes[1][0]
    assert origin == site
    return destination


def work_rays(surveys, home):
    ends = [home, *P["peers"](home)]
    assert not surveys["None"] and set(surveys) == {"None", *map(str, ends)}
    H = {}
    for buyer in ends:
        logs, _ = signed(surveys[str(buyer)], False)
        issues = Counter(
            h for h, pg in logs.items() for side, v, _ in pg if side == "out"
        )
        assert set(issues) == set(ends)
        for h in ends:
            H[h, buyer] = Q(issues[h], 3 * 384)

    def sq(i, j):
        return H[i, i] + H[j, j] - H[i, j] - H[j, i]

    lengths = {b: sq(home, b) for b in ends[1:]}
    x, y, z = ends[1:]

    def inner(b, c):
        return (lengths[b] + lengths[c] - sq(b, c)) / 2

    xy, xz, yz = inner(x, y), inner(x, z), inner(y, z)
    determinant = lengths[x] * lengths[y] * lengths[z] + 2 * xy * xz * yz
    assert determinant > lengths[x] * yz**2 + lengths[y] * xz**2 + lengths[z] * xy**2
    angles = []
    for b, c in combinations(ends[1:], 2):
        dot = (lengths[b] + lengths[c] - sq(b, c)) / 2
        assert dot * dot < lengths[b] * lengths[c]
        angles.append(degrees(acos(float(dot) / sqrt(float(lengths[b] * lengths[c])))))
    return lengths, angles


def cut_ranges(lead, rows):
    readings = {160: [], 1940: []}
    for key, row in rows.items():
        site = int(key.split("/")[2])
        flight = free_path(lead[key], 1950)
        j = flight.index(site)
        assert flight[j + 1] == flight[j - 1]
        assert (
            free_path(row["cut"], 1950) == flight[: j + 1] and "1603" not in row["cut"]
        )
        ends = (1940, 160, 1603, 1947, 417, 1601)
        bids = {}
        assert set(row["survey"]) == {"None", *map(str, ends)}
        for buyer, raw in row["survey"].items():
            log, _ = signed(raw, False)
            bids[buyer] = Counter(
                h for h, page in log.items() for s, v, t in page if s == "out"
            )

        def squared(a, b):
            def response(x, y):
                return Q(bids[str(y)][x] - bids["None"][x], 3 * 384)

            return response(a, a) + response(b, b) - response(a, b) - response(b, a)

        radii = (squared(160, 1603), squared(1940, 1603))
        bond = squared(site, flight[j - 1])
        assert min(*radii, bond) > 0
        readings[site].append((*radii, bond))
    for site, cols in readings.items():
        assert cols
        print(
            "At the actual free landing",
            site,
            "ranges to 1603 from 160 and 1940; bound 4L:",
            [
                (min(sqrt(float(q)) for q in c), max(sqrt(float(q)) for q in c))
                for c in zip(*cols)
            ][:2],
            (
                min(4 * sqrt(float(q)) for _, _, q in cols),
                max(4 * sqrt(float(q)) for _, _, q in cols),
            ),
        )
    return readings


def main():
    rows = load(HERE / "receipts.json.gz")
    surveys = load(HERE / "survey.json.gz")
    reference = load(HERE.parent / "flight.json.gz")
    lead = load(HERE / "lead.json.gz")
    assert rows.keys() == surveys.keys() == lead.keys() and len(rows) == 64
    by_site = {1940: [], 160: []}
    reverse, spans, restored = Counter(), {1940: set(), 160: set()}, 0
    outgoing = {}
    shell_hops = {}
    height = []
    for key, row in rows.items():
        sector, source, site, count = key.split("/")
        sector, site, count = map(int, (sector, site, count))
        first = f"{sector}/{source}/{site}/0"
        old = reference[f"{sector}/1/{source}/2/0"]
        assert row["formation"] == old["formation"] == old["0"]
        if count == 0:
            assert all(
                old["1"].get(h, "")
                == old["formation"].get(h, "") + row["flight"].get(h, "")
                for h in old["1"].keys() | row["flight"].keys()
            )
        commands, _ = signed(row["command"], False)
        moves = [(h, v) for h, pg in commands.items() for s, v, t in pg if s == "out"]
        assert len(moves) == count and all(h == site for h, v in moves)
        assert [v for h, v in moves] == [
            first_door(rows[f"{sector}/{source}/{site}/{k}"]["door"], site)
            for k in range(count)
        ]
        cost = PREV["price"](row["source"])
        assert cost == (1 if source in ("direct", "routed") else 2)
        path = free_path(row["flight"])
        j = path.index(site)
        before, after = path[j - 1], path[j + 1]
        earlier = free_path(lead[key], 1950)
        assert earlier[: j + 3] == [1950] + path[: j + 2]
        assert 1603 not in path[: j + 2]
        prior_path = free_path(rows[first]["flight"])
        assert path[: j + 1] == prior_path[: prior_path.index(site) + 1]
        assert after == first_door(row["door"], site)
        outgoing[sector, source, site, count] = after
        if count == 0:
            shell_hops[sector, source, site] = path.index(1603) - j
        L2, angles = work_rays(surveys[key], site)
        by_site[site].extend(angles)
        if count == 3:
            assert row["flight"] == rows[first]["flight"]
            assert lead[key] == lead[first]
            assert surveys[key] == surveys[first]
            restored += 1
        if before == after:
            reverse[site] += 1
            earlier_logs, _ = signed(lead[key], False)
            origin = earlier[j - 1]
            assert earlier_logs[before][:3] == [
                ("in", origin, 0),
                ("out", site, 0),
                ("in", site, 0),
            ]
            spans[site].add(L2[before])
            if site == 160:
                # Two different physical incoming receipts at the previous
                # station enclose its issue, the turn and the direct return.
                logs, _ = signed(row["flight"], False)
                assert logs[before][:3] == [
                    ("in", path[j - 2], 0),
                    ("out", site, 0),
                    ("in", site, 0),
                ]
                assert j >= 2
        height.extend(L2.values())
    for sector in (4, 2):
        for source in ("direct", "vacant", "routed", "diverted"):
            for site in (1940, 160):
                d = [outgoing[sector, source, site, k] for k in range(4)]
                assert len(set(d[:3])) == 3 and d[-1] == d[0]
                partner = {
                    "direct": "vacant",
                    "vacant": "direct",
                    "routed": "diverted",
                    "diverted": "routed",
                }[source]
                assert d == [outgoing[sector, partner, site, k] for k in range(4)]
    print("Restored complete free paths and independent survey books:", restored)
    print("Reversals including repeated phase zero:", dict(reverse))
    print(
        "Source contacts ahead of the tested encounters on the original flights:",
        sorted(set(shell_hops.values())),
    )
    print(
        "Directions between work rays by site:",
        {s: (min(a), max(a)) for s, a in by_site.items()},
    )
    print("Squared contact lengths for the locally clocked reversals:", spans)
    print(
        "Measured squared work lengths over all command and source settings:",
        min(height),
        max(height),
    )
    cuts = load(HERE / "ranges.json.gz")
    assert len(cuts) == sum(reverse.values())
    assert all(values == {Q(5, 9)} for values in spans.values())
    readings = cut_ranges(lead, cuts)
    assert all(
        0 < r160 < r1940 for cols in readings.values() for r160, r1940, _ in cols
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
