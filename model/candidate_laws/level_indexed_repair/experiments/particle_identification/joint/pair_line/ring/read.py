"""Recover the complete restoration and its surviving historical witnesses."""

from collections import Counter
import gzip
import json
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
PREVIOUS = HERE.parents[1] / "recurring_charge"
old = runpy.run_path(str(PREVIOUS / "read.py"))
meter, assay, decode, signed = (
    old[k] for k in ("meter", "assay", "read_books", "signed")
)


def balances(frame_list, roster, stock, hands):
    traffic = Counter()
    last_lane = None
    for frame in frame_list:
        local, paid = decode(frame, roster)
        lanes = {u % 2 for u, v, tag in paid}
        assert len(lanes) == 1
        last_lane = next(iter(lanes))
        for u, events in local.items():
            for kind, v, tag in events:
                assert tag == 0
                if kind == "out":
                    assert stock[u] > 1 and v == roster[str(u)][0][hands[u]]
                    hands[u] = (hands[u] + 1) % 3
                    stock[u] -= 1
                else:
                    stock[u] += 1
        traffic.update(paid)
    assert all(0 <= n <= 1 for n in stock.values())
    return traffic, last_lane


def panel(capture, sites, roster, stock, hands, offsets):
    sides = assay(capture["assay"], roster, offsets)
    assert all(sides[u] == offsets[u][hands[u]] for u in offsets)
    for u, attempts in zip(sites, capture["prices"], strict=True):
        assert len(attempts) - 1 == max(0, 2 - stock[u])
        for i, attempt in enumerate(attempts):
            _, paid = decode(attempt["books"], roster)
            if i + 1 == len(attempts):
                assert attempt["status"] == 0 and paid == {
                    (u, roster[str(u)][0][hands[u]], 0): 1
                }
            else:
                assert attempt == {"status": 8, "books": {}}
    return sides


def main():
    with gzip.open(HERE / "books.json.gz") as stream:
        data = json.load(stream)
    with gzip.open(PREVIOUS / "books.json.gz") as stream:
        previous = json.load(stream)
    ring, rim = data["ring"], data["rim"]
    sites = ring + rim
    assert len(ring) == 6 and len(set(sites)) == 12
    for pri, roster in enumerate(data["rosters"]):
        q, off = meter(roster, previous["support"], previous["reporters"])
        assert len(q) == 36 and len(off) == 85
        assert [signed(q.get(v, 0)) for v in ring] == [0, -1, 0, 1, 0, -1]
        assert [signed(-q.get(v, 0)) for v in rim] == [1, 0, 0, 0, 0, 0]
        opening = Counter()
        expected = Counter()
        for i, (u, v) in enumerate(zip(ring, rim, strict=True)):
            doors = roster[str(u)][0]
            assert set(doors) == {v, ring[i - 1], ring[(i + 1) % 6]}
            opening[u] = (doors.index(v) + 1) % 3
            opening[v] = roster[str(v)][0].index(u)
            expected.update((u, w, 0) for w in doors)
        result = {}
        for mode in ("quiet", "turn", "holes", "no_holes", "missing", "changed"):
            case = data["cases"][f"{pri}/{mode}"]
            grants = {
                "quiet": rim,
                "turn": ring,
                "holes": [],
                "no_holes": sites,
                "missing": [v for v in ring if v != ring[1]],
                "changed": ring,
            }[mode]
            assert case["grants"] == grants
            stock = Counter(ring + grants)
            hands = opening.copy()
            if mode == "changed":
                hands[ring[1]] = (hands[ring[1]] - 1) % 3
            pre = panel(case["admission"], sites, roster, stock, hands, off)
            if mode == "quiet":
                reference = pre
            change = {
                v: signed(
                    q.get(v, 0) * (stock[v] - int(v in sites)) + pre[v] - reference[v]
                )
                for v in off
            }
            if mode == "turn":
                assert {v: n for v, n in change.items() if n} == {
                    ring[1]: -1,
                    ring[3]: 1,
                    ring[5]: -1,
                    rim[0]: 1,
                }
            traffic, lane = balances(case["science"], roster, stock, hands)
            assert case["nextLane"] == (0 if lane is None else 1 - lane)
            panel(case["cleared"], sites, roster, stock, hands, off)
            remaining = {
                v: stock[v] - int(v in sites)
                for v in set(stock) | set(sites)
                if stock[v] != int(v in sites)
            }
            turns = {
                v: (hands[v] - opening[v]) % 3 for v in hands if hands[v] != opening[v]
            }
            stock[ring[0]] += 1
            probe, _ = balances(case["probe"], roster, stock, hands)
            result[mode] = (
                traffic,
                remaining,
                turns,
                case["nextLane"],
                case["probe"],
                sum(probe.values()),
            )
        quiet, active, changed, missing = (
            result[m] for m in ("quiet", "turn", "changed", "missing")
        )
        assert not quiet[0] and active[0] == changed[0] == expected
        assert (
            quiet[1:] == active[1:] and active[1:4] == ({}, {}, 0) and active[-1] == 38
        )
        assert changed[1:3] == ({}, {ring[1]: 2}) and changed[-1] == 31
        assert sum(missing[0].values()) == 17 and missing[1:3] == (
            {rim[1]: -1},
            {ring[1]: 2},
        )
        assert not result["holes"][0] and result["holes"][1] == dict.fromkeys(rim, -1)
        extra = result["no_holes"]
        assert sum(extra[0].values()) == 48 and sorted(extra[1].values()) == [1] * 6
        # The exterior neighbour witnesses the last payment from its ring site.
        frames = data["cases"][f"{pri}/turn"]["science"]
        credits = Counter()
        witness = []
        for frame in frames:
            local, _ = decode(frame, roster)
            for u, events in local.items():
                for direction, v, _ in events:
                    if direction == "in":
                        credits[u] += 1
                    if (u, v) in ((ring[1], rim[1]), (rim[1], ring[1])):
                        witness.append((u, direction, credits[u]))
        assert sorted(witness) == sorted([(ring[1], "out", 2), (rim[1], "in", 1)])
    print(
        "18 bilateral payments; all stocks and ready doors restored. A common fresh grant pays 38 times."
    )
    print(
        "The changed door gives the same 18 directed tickets but 31 fresh payments; one missing grant gives 17."
    )


if __name__ == "__main__":
    main()
