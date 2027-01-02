"""Bound first contact on the census menu and compare the catch at 248."""

from pathlib import Path
from collections import Counter

HERE = Path(__file__).resolve().parent


def pairs(roster, sink, buyers, phase, origins, after):
    # Initially occupied sites lie in five layers. The caller checks that the
    # full earlier journals have no extra enrolled homes at the parked cut.
    covered = {0}
    for _ in range(5):
        covered |= {v for h in covered for v in roster[h][0]}
    assert len(covered) == 55 and covered <= buyers and 207 not in buyers
    count = 0
    for u, prefix in origins.items():
        turns = Counter(prefix[:-1])
        base = {h: (k + turns[h]) % 3 for h, k in phase.items()}
        for first in buyers:
            path = after[u][first]
            assert 207 not in path
            next_doors = base.copy()
            for h in path[:-1]:
                next_doors[h] = (next_doors[h] + 1) % 3
            end = path[-1]
            assert end not in next_doors
            # A newly filled home may pay on the next probe. Cover every door.
            for k in range(1 if end == sink else 3):
                if end != sink:
                    next_doors[end] = k
                for second in buyers:
                    count += 1
                    hands = next_doors.copy()
                    v = second
                    for _ in range(10000):
                        if v not in hands:
                            break
                        h = v
                        v = roster[h][0][hands[h]]
                        hands[h] = (hands[h] + 1) % 3
                    else:
                        raise AssertionError("unresolved path")
                    assert v != 207
    assert count == 248976
    print(
        "No contact at 207 in 84,672 ordered pairs, covering 248,976 door assignments."
    )


def check(load, plain, route, meter, expected, versions, roster, sink, after, data):
    records = load(HERE / "late.json.gz")
    assert set(records) == {"plain", "marked"}
    readings = {}

    def add(counts, books):
        counts.update({int(h): len(bytes.fromhex(w)) for h, w in books.items()})

    for mode, starts in records.items():
        assert set(starts) == set(data)
        for key, trial in starts.items():
            u = int(key)
            present = mode == "marked"
            bit = int(present and u == 25)
            prior = data[key]
            assert trial["admission"] == prior["purchase"]
            assert trial["prefix"] == (
                prior["source"] if present else plain(prior["source"])
            )
            assert set(trial["data"]) == {"original", "parked", "replaced"}
            pre = versions.copy()
            add(pre, trial["prefix"])
            assert pre[207] == 1 and pre[248] == 0
            for arm, case in trial["data"].items():
                missing = int(arm == "parked")
                ticket = [207, 1, 1]
                balance = case["balance"]
                assert (
                    case["parked"]
                    == balance["intervention"]
                    == (ticket if arm != "original" else None)
                )
                assert (
                    case["restored"]
                    == balance["replacement"]
                    == (ticket if arm == "replaced" else None)
                )
                assert not balance["suffix"]
                paid = pre.copy()
                for job, site in zip(
                    balance["meters"], [89, 143, 207, 89, 143], strict=True
                ):
                    units = 1 - int(site == 207) * missing
                    price = meter["check_meter"](
                        dict(job, books=plain(job["books"])),
                        expected[str(site)],
                        units,
                        paid,
                        roster,
                        sink,
                    )
                    assert price == 4 - units
                assert set(balance["probes"]) == {"7", "52"}
                for buyer, probe in balance["probes"].items():
                    h = int(buyer)
                    assert probe["purchase"] == [h, paid[h], 1]
                    assert route(h, plain(probe["books"])) == after[u][h]
                for measured, label in enumerate(("direct", "measured")):
                    counts = (paid if measured else pre).copy()
                    steps = case[label]
                    assert len(steps) == 4
                    credits = 1 + measured * 4
                    for n, step in enumerate(steps, 1):
                        books = step["books"]
                        assert step["purchase"] == [162, counts[162], 1]
                        assert books == case["direct"][n - 1]["books"]
                        assert (
                            plain(books)
                            == records["plain"][key]["data"][arm][label][n - 1]["books"]
                        )
                        path = route(162, plain(books))
                        assert path[1] == [203, 125, 207, 203][n - 1]
                        if n < 3:
                            assert 207 not in path
                        if n == 3:
                            assert path == ([162, 207] if missing else [162, 207, 248])
                        if n == 4:
                            assert path == [
                                162,
                                203,
                                162,
                                125,
                                158,
                                125,
                                162,
                                207,
                                248 if missing else 254,
                            ]
                        credits += path[1:].count(207)
                        if n == 3 + missing:
                            assert path[-2:] == [207, 248]
                            assert credits == 2 + missing + 4 * measured
                            assert bytes.fromhex(books["248"]) == bytes(
                                [3 + roster[248][1].index(207) + 8 * bit]
                            )
                            reading = [1 + measured, prior["first"][1], credits, bit]
                            assert step["readings"] == [reading]
                            if present and not measured:
                                assert readings.setdefault(
                                    tuple(reading), (u, 3 + missing)
                                ) == (u, 3 + missing)
                        else:
                            assert 248 not in path and step["readings"] == []
                        add(counts, books)
    assert len(readings) == 6
    print("At 248, one live receipt separates all six origin and price pairs.")
