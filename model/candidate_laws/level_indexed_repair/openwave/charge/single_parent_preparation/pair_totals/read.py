"""Infer the six local work readings from separately purchased jobs on six pairs."""

from collections import Counter
from fractions import Fraction
from itertools import combinations, product
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
PREP = run_path(str(HERE.parent / "read.py"))
PRIMARY = run_path(str(PREP["OLD"] / "read.py"))
TRIANGLES = ((0, 1, 2), (3, 4, 5))
EDGES = tuple(combinations(range(6), 2))
TRAIN = tuple(edge for tri in TRIANGLES for edge in combinations(tri, 2))
HELD = tuple(edge for edge in EDGES if edge not in TRAIN)
PANELS = {"all": range(6), "even": (0, 2, 4), "odd": (1, 3, 5)}


def coverage(group, solo, ring, rim):
    """Require matching solo paths with disjoint active laboratories after their parent."""
    chosen, counts = {}, Counter()
    roster = {int(u): v for u, v in group["roster"].items()}
    source = ring[2]
    for key, cuts in sorted(group["survey"].items()):
        final = PRIMARY["match"](key, cuts, ring + rim, group["roster"])[-1]
        pair = tuple(sorted(rim.index(u) for u in next(iter(final))))
        assert all({rim.index(a), rim.index(b)} == set(pair) for a, b in final)
        joint = {
            u: b"".join(bytes.fromhex(c.get(str(u), "")) for c in cuts)
            for u in ring + rim
        }
        used = {u for u, book in joint.items() if book and u != source}
        arms = []
        for name, door in (("A", 2), ("B", 0), ("C", 1)):
            hands = dict(zip(ring, map(int, key), strict=True))
            hands[source] = door
            words = PREP["decode"](solo[key][name])
            path = PREP["follow"](words, roster, source, hands)
            region = set(path) - {source}
            if all(words[v] == joint[v] for v in region):
                arms.append((region, path[-1]))
        counts["all"] += 1
        for (left, a), (right, b) in combinations(arms, 2):
            if (
                left.isdisjoint(right)
                and left | right == used
                and {rim.index(a), rim.index(b)} == set(pair)
            ):
                chosen.setdefault(pair, key)
                counts["disjoint"] += 1
                break
    assert set(chosen) == set(EDGES) and counts == {"all": 243, "disjoint": 194}
    return chosen


def purchased(jobs, rim, roster, name):
    statuses, pages = jobs[name]
    offered = [rim[i] for i in PANELS[name]]
    assert len(statuses) == len(offered)
    assert all(s in (0, 8) for s in statuses)
    expected = {}
    for u, status in zip(offered, statuses, strict=True):
        if status == 8:
            continue
        v = roster[str(u)][0][0]
        assert v not in rim and str(v) not in expected
        expected[str(u)] = "00"
        slot = roster[str(v)][1].index(u)
        expected[str(v)] = bytes([slot + 3]).hex()
    assert pages == expected
    return len(pages) // 2


def infer(totals):
    charges = [None] * 6
    for tri in TRIANGLES:
        for i in tri:
            j, k = (j for j in tri if j != i)

            def total(a, b):
                return totals[tuple(sorted((a, b)))]

            charges[i] = Fraction(total(i, j) + total(i, k) - total(j, k), 2)
    return charges


def controls():
    # The triangle estimator amplifies an independently bounded edge error by at most 3/2.
    for s in product((-1, 1), repeat=3):
        assert abs(Fraction(s[0] + s[1] - s[2], 2)) <= Fraction(3, 2)
    values = [Fraction(3, 2)] + [Fraction(-1, 2)] * 5
    assert {values[i] + values[j] for i, j in EDGES} == {-1, 1}
    # Every deterministic sharp neutral triangle over Z/3 has zero triality at every vertex.
    assert [
        t
        for t in product(range(3), repeat=3)
        if all((t[i] + t[j]) % 3 == 0 for i, j in combinations(range(3), 2))
    ] == [(0, 0, 0)]
    # A contextual two-body preparation produces identical +/- marginals on every edge.
    trials = [(1, 2), (2, 1)]
    assert all((a + b) % 3 == 0 for a, b in trials)
    assert (
        Counter(a for a, _ in trials) == Counter(b for _, b in trials) == {1: 1, 2: 1}
    )
    # The analogous sharp electric pair total 2 conceals halves on both ends.
    assert all(
        a + b == 2
        for a, b in [(Fraction(1, 2), Fraction(3, 2)), (Fraction(3, 2), Fraction(1, 2))]
    )


def check():
    data = PREP["load"](HERE / "offers.json.gz")
    alternates = PREP["load"](HERE / "alternatives.json.gz")
    primary = PREP["load"](PREP["OLD"] / "books.json.gz")
    solos = PREP["load"](HERE.parent / "books.json.gz")
    ring, rim = primary["ring"], primary["rim"]
    assert len(data) == 2
    results = []
    for mode, result in enumerate(data):
        group = primary["groups"][mode]
        chosen = coverage(group, solos[mode]["rows"], ring, rim)
        assert set(chosen.values()) == set(result["rows"])
        all_values = {}
        for edge, key in chosen.items():
            row = result["rows"][key]
            assert row["0"]["flight"] == {}
            assert row["1"]["flight"] == solos[mode]["rows"][key]["A"]
            cuts = group["survey"][key]
            expected = {
                str(u): "".join(c.get(str(u), "") for c in cuts) for u in ring + rim
            }
            assert row["2"]["flight"] == {u: w for u, w in expected.items() if w}
            assert all(result["roster"][str(u)] == group["roster"][str(u)] for u in rim)
            alt = alternates[mode][key]
            assert alt["arm"] in ("B", "C")
            assert alt["flight"] == solos[mode]["rows"][key][alt["arm"]]
            assert purchased({"all": alt["all"]}, rim, result["roster"], "all") == 1

            def success(replies):
                return {i for i, status in enumerate(replies[0]) if status == 0}

            a = success(row["1"]["jobs"]["all"])
            b = success(alt["all"])
            assert a.isdisjoint(b) and a | b == set(edge) and len(a) == len(b) == 1
            # Both solo books cover disjoint regions of the actual pair, outside the parent.
            parent = str(ring[2])
            first_lab = set(row["1"]["flight"]) - {parent}
            second_lab = set(alt["flight"]) - {parent}
            assert first_lab.isdisjoint(second_lab)
            assert first_lab | second_lab == set(row["2"]["flight"]) - {parent}
            for book, region in (
                (row["1"]["flight"], first_lab),
                (alt["flight"], second_lab),
            ):
                assert all(book[u] == row["2"]["flight"][u] for u in region)
            all_values[edge] = {}
            for count in ("0", "1", "2"):
                jobs = row[count]["jobs"]
                assert set(jobs) == set(PANELS)
                values = {
                    name: purchased(jobs, rim, result["roster"], name)
                    for name in PANELS
                }
                assert values["all"] == int(count) == values["even"] + values["odd"]
                all_values[edge][count] = values
        report = {}
        for panel in PANELS:
            training = {e: all_values[e]["2"][panel] for e in TRAIN}
            local = infer(training)
            forecasts = {e: local[e[0]] + local[e[1]] for e in HELD}
            assert all(forecasts[e] == all_values[e]["2"][panel] for e in HELD)
            report[panel] = {"local": local, "held": forecasts}
        assert report["all"]["local"] == [1] * 6
        assert report["even"]["local"] == [1, 0, 1, 0, 1, 0]
        assert report["odd"]["local"] == [0, 1, 0, 1, 0, 1]
        distribution = Counter(report["even"]["held"].values())
        changes = sum(
            report["even"]["held"][e] != report["odd"]["held"][e] for e in HELD
        )
        assert distribution == {0: 2, 1: 5, 2: 2} and changes == 4
        results.append((chosen, report))
    assert results[0] == results[1]
    controls()
    return results[0]


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    covered, report = check()
    print(
        "All 15 pairs have disjoint solo records. Calibration triangles:",
        {e: covered[e] for e in TRAIN},
    )
    print(
        "Open even catchers. Held pair → observed jobs:",
        {e: int(v) for e, v in report["even"]["held"].items()},
    )

    deck = json.loads((HERE / "replay.json").read_text())
    assert deck["id"] == "six-catchers-pair-totals" and deck["rows"] == [
        "OW-01",
        "OW-12",
    ]
    assert all((HERE / frame["evidence"]).is_file() for frame in deck["frames"])
    values = [[v["value"] for v in frame["values"]] for frame in deck["frames"]]
    assert values[0] == [str(len(covered)), str(len(TRAIN)), str(len(HELD))]
    dist = Counter(report["even"]["held"].values())
    changes = sum(report["even"]["held"][e] != report["odd"]["held"][e] for e in HELD)
    assert values[1] == [
        f"{len(HELD)} / 9",
        ", ".join(str(dist[i]) for i in range(3)),
        str(changes),
    ]
    assert values[2] == ["1", "1/2", "0"]
