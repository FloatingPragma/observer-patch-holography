"""Certify causal enclosure, retained work and the two-clock readout from bilateral books."""

import argparse
from collections import Counter, defaultdict
from fractions import Fraction
import gzip
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent


def decode(shot, roster):
    issued, received = {}, {}
    events = defaultdict(list)
    deposits = {(u, version): sum(amounts) for u, version, amounts in shot["grants"]}
    assert all(u in (0, 3, 7, 18) and n > 0 for (u, _), n in deposits.items())
    for label, tape in shot["books"].items():
        u = int(label)
        local = roster[label]
        stock = local["opening"]
        hand = local["hand"]
        turns, hits = Counter(), Counter()
        for i, w in enumerate(bytes.fromhex(tape)):
            stock += deposits.pop((u, i), 0)
            side = w & 7
            if side < 3:
                assert side == hand and stock > 1
                hand = (hand + 1) % 3
                v = local["doors"][side]
                turns[v] += 1
                key = (u, v, turns[v])
                issued[key] = w >> 3
                stock -= 1
                kind = "pay"
            else:
                v = local["priority"][side - 3]
                hits[v] += 1
                key = (v, u, hits[v])
                received[key] = w >> 3
                stock += 1
                kind = "take"
            events[u].append((kind, v, stock))
    assert not deposits and issued == received and all(x == 0 for x in issued.values())
    return events


def kinds(events, home):
    return [(op, v) for op, v, _ in events[home]]


def read_trial(shot, roster):
    events = decode(shot, roster)
    clocks = kinds(events, 0)
    total = clocks.count(("take", 3))
    assert total == shot["total"] and len(events[3]) == 3 * total
    assert all(op == "pay" for op, _, _ in events[3])
    assert [v for op, v in clocks if op == "pay"] == [5, 7]
    on = ("take", 7) in clocks
    assert on == shot["science"]
    paid = kinds(events, 7)
    direct = [(version, amounts) for u, version, amounts in shot["grants"] if u == 7]
    assert direct == ([(0, [1])] if shot["substitute"] else [])
    if on:
        scientific_arrivals = paid.count(("take", 18))
        assert scientific_arrivals == 2 - len(direct)
        assert paid == [("take", 18)] * scientific_arrivals + [
            ("pay", 0),
            ("take", 0),
            ("pay", 16),
        ]
        stocks = [stock for _, _, stock in events[7]]
        assert stocks == ([2, 1, 2, 1] if direct else [1, 2, 1, 2, 1])
        assert len(events[18]) == (1 if direct else 4) and all(
            op == "pay" for op, _, _ in events[18]
        )
        candidates = ["scientific"] * scientific_arrivals + ["local"] * len(direct)
        assert len(candidates) == 2
        survivors = sorted(
            set(
                candidates[:i].count("scientific")
                + candidates[i + 1 :].count("scientific")
                for i in range(len(candidates))
            )
        )
        # Between 7's consecutive acknowledgement and return entries, no other
        # local transfer or deposit touches its one remaining source unit.
        ack = clocks.index(("take", 7))
        stop = clocks.index(("pay", 7))
        assert ack < stop
        enclosed = clocks[ack + 1 : stop].count(("take", 3))
        assert enclosed == total - shot["before"]
        for u, sender, target in [(16, 7, 29), (29, 16, 14), (14, 29, 5)]:
            assert kinds(events, u) == [("take", sender), ("pay", target)]
    else:
        assert not events[18] and paid == [("take", 0)]
        assert not events[16] and not events[29] and not events[14]
        enclosed = None
        survivors = []

    orders = [i for i, (op, _) in enumerate(clocks) if op == "pay"]
    stamps = [sum(op == "take" for op, _ in clocks[:i]) for i in orders]
    if on:
        predicted = [1 + shot["before"] if shot["prompt"] else 1 + total, 1 + total]
        assert stamps == predicted
    assert kinds(events, 5) == ([("take", 0), ("take", 14)] if on else [("take", 0)])
    exterior = shot["exterior"]
    assert set(exterior) == set(shot["books"]) - {"0"}
    for key, entries in exterior.items():
        assert len(entries) == len(bytes.fromhex(shot["books"][key])) + 1
    local = exterior["5"]
    assert local[0]["kind"] == "opening" and local[0]["clock"]["credit"] == 0
    assert [e["kind"] for e in local[1:]] == ["credit"] * (1 + int(on))
    assert [e["clock"]["credit"] for e in local[1:]] == list(range(1, len(local)))
    assert [e["latestForeignCredit"] for e in local[1:]] == stamps[: 1 + int(on)]
    return dict(
        total=total,
        enclosed=enclosed,
        reports=stamps[: 1 + int(on)],
        trapTask=int(on),
        possibleScientificOccupancies=survivors,
        local=json.dumps(local, sort_keys=True),
        exterior=json.dumps(exterior, sort_keys=True),
    )


def check():
    archive = json.loads(gzip.decompress((HERE / "books.json.gz").read_bytes()))
    result = []
    assert [p["reverse"] for p in archive] == [False, True]
    for panel in archive:
        classes = defaultdict(lambda: defaultdict(set))
        exterior_classes = defaultdict(set)
        blanks, examples, cuts = 0, [], set()
        paired = defaultdict(dict)
        for t in panel["shots"]:
            data = read_trial(t, panel["roster"])
            if data["enclosed"] is None:
                blanks += 1
                continue
            n, prompt = data["total"], t["prompt"]
            if n == 13 and t["before"] == 4:
                paired[prompt][bool(t["substitute"])] = data
            if t["substitute"]:
                continue
            cuts.add((n, data["enclosed"], prompt))
            classes[n, prompt][data["local"]].add(data["enclosed"])
            exterior_classes[n, prompt].add(data["exterior"])
            if n == 13 and t["before"] == 4:
                examples.append(
                    {k: v for k, v in data.items() if k not in ("local", "exterior")}
                )
        assert cuts == {
            (n, j, p) for n in (0, 8, 13) for j in range(n + 1) for p in (False, True)
        }
        assert blanks == 6 and len(panel["shots"]) == len(cuts) + blanks + 2
        for compare in paired.values():
            original, substitute = compare[False], compare[True]
            for field in ("local", "reports", "enclosed", "trapTask"):
                assert original[field] == substitute[field]
            assert original["possibleScientificOccupancies"] == [1]
            assert substitute["possibleScientificOccupancies"] == [0, 1]
        scores = []
        for (n, prompt), observations in sorted(classes.items()):
            possible = [sorted(v) for v in observations.values()]
            assert len(exterior_classes[n, prompt]) == len(possible)
            assert sorted(k for values in possible for k in values) == list(
                range(n + 1)
            )
            radius = max(Fraction(max(v) - min(v), 2) for v in possible)
            assert radius == (0 if prompt else Fraction(n, 2))
            scores.append(
                dict(
                    referenceTicks=n,
                    firstReport="at acknowledgement" if prompt else "at closure",
                    distinctReaderBooks=len(possible),
                    distinctPooledExteriorBooks=len(exterior_classes[n, prompt]),
                    bestExactSuccess=str(Fraction(len(possible), n + 1)),
                    worstIntervalError=str(radius),
                )
            )
        result.append(
            dict(
                cases=len(panel["shots"]),
                blanks=blanks,
                substitution=dict(
                    cases=len(paired),
                    identicalReaderBooks=True,
                    enclosedTicks=9,
                    scientificOccupancies=paired[True][True][
                        "possibleScientificOccupancies"
                    ],
                ),
                examples=examples,
                scores=scores,
            )
        )
    assert result[0] == result[1]
    return result[0]


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Enable assertions")
    data = check()
    out = json.dumps(data, indent=2, sort_keys=True) + "\n"
    p = HERE / "readings.json"
    if args.record:
        p.write_text(out)
    assert out == p.read_text()
    print("Both priorities certify the 14 held intervals and the task at 16.")
