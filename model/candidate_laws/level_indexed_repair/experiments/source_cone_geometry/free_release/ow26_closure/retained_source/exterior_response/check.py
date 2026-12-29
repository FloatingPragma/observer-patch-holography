"""Read exterior receipts, their causal routes, and every funded restoration from both endpoints."""

from collections import Counter
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
LEDGER = run_path(str(HERE.parent / "read_rest_work.py"))["ledger"]


def decode(row, books):
    roster = row["rosters"]
    local = {}
    paid, received = Counter(), Counter()
    for name, raw in books.items():
        h = int(name)
        events = []
        for w in bytes.fromhex(raw):
            op = w & 7
            assert op < 6
            inbound = op >= 3
            v = roster[name]["incoming" if inbound else "doors"][op % 3]
            events.append((inbound, v, w >> 3))
            if inbound:
                received[v, h, w >> 3] += 1
            else:
                paid[h, v, w >> 3] += 1
        local[h] = events
    assert paid == received
    return local, paid


def joined(stages):
    out = {}
    for panel in stages:
        for h, w in panel.items():
            out[h] = out.get(h, "") + w
    return out


def price(row, home, reading):
    cost, words = reading
    local, paid = decode(row, words)
    assert (
        cost in (1, 2)
        and paid.total() == 1
        and len(local[home]) == 1
        and not local[home][0][0]
    )
    return cost


def check(data, reference):
    primary = data["primary"]
    rows = primary["rows"]
    homes = primary["homes"]
    y = primary["y"]
    assert (
        homes == reference["targets"][0] and primary["starts"] == reference["launches"]
    )
    assert set(rows) == {"paid", "blank", "direct", "pair", "third", "rotated"}
    assert len(set([*homes, y, 12, 15, 10, 2])) == 8
    assert primary["rosters"]["12"]["doors"][0] == y
    controls = {
        "joint",
        "ring",
        "outside",
        "idle",
        "ring-first",
        "outside-first",
        "substitute",
        *[f"sector-{i}" for i in range(1, 5)],
    }
    for load, row in rows.items():
        assert set(row["shots"]) == controls
        decode(primary, row["preparation"])
        enrolled = load in {"paid", "direct", "pair"}
        for mode, trial in row["shots"].items():
            for w in trial["stages"]:
                decode(primary, w)
            local, tickets = decode(primary, joined(trial["stages"]))
            signal = enrolled and mode in {"joint", "ring-first", "outside-first"}
            ghost = mode == "substitute"
            assert local.get(y, []) == ([(True, 12, 0)] if signal or ghost else [])
            assert price(primary, y, trial["prices"][str(y)]) == (
                1 if signal or ghost else 2
            )
            for h in homes:
                price(primary, h, trial["prices"][str(h)])
            if load in {"paid", "direct"}:
                assert all(trial["prices"][str(h)][0] == 1 for h in homes)
            if load == "pair":
                assert [trial["prices"][str(h)][0] for h in homes] == [1, 1, 2]
            if mode not in ("idle", "ring"):
                assert local[15] == [(False, 10, 0), (False, 12, 0)] and local[10] == [
                    (True, 15, 0)
                ]
            if signal:
                order = [25, 15] if mode == "ring-first" else [15, 25]
                assert local[12] == [(True, v, 0) for v in order] + [(False, y, 0)]
                assert tickets[7, 2, 0] == tickets[2, 25, 0] == tickets[25, 12, 0] == 1
            if ghost:
                assert local[12] == [(True, 15, 0), (False, y, 0)] and set(
                    local
                ).isdisjoint(homes)
            if mode == "ring-first":
                assert set(map(int, trial["stages"][1])).isdisjoint(homes)

    def trial(load, mode):
        return rows[load]["shots"][mode]

    full = trial("paid", "joint")
    assert (
        full["stages"]
        == trial("direct", "joint")["stages"]
        == trial("pair", "joint")["stages"]
    )
    assert full["prices"][str(y)] == trial("blank", "substitute")["prices"][str(y)]

    # Restore the same complete working profile after the two independent releases.
    roster = primary["rosters"]
    probe = [0, 15, 15, 15]
    goal = LEDGER(
        roster, [2, 2, 2, *probe], [rows["paid"]["preparation"], *full["stages"]]
    )
    assert goal[0].total() == 7
    blank = trial("blank", "joint")["stages"]
    assert (
        len(primary["bids"]) == 8
        and len({tuple(s["subset"]) for s in primary["bids"]}) == 8
    )
    for test in primary["bids"]:
        subset = test["subset"]
        assert set(subset) <= set(homes)
        stock, hands, paid = LEDGER(roster, [*probe, *subset], [*blank, test["suffix"]])
        assert (
            (stock == goal[0] and hands == goal[1])
            == test["restored"]
            == (len(subset) == 3)
        )
        assert paid[12, y] == int(7 in subset and 25 in subset)

    for setting, marked in data["lamps"].items():
        bits = int(setting)
        for load, row in marked["rows"].items():
            for mode, t in row["shots"].items():
                words = joined(t["stages"])
                plain = joined(trial(load, mode)["stages"])
                assert {
                    h: bytes(x & 7 for x in bytes.fromhex(raw))
                    for h, raw in words.items()
                } == {h: bytes.fromhex(raw) for h, raw in plain.items()}
                local, paid = decode(marked, words)
                for u, v, tag in paid:
                    if tag & 1:
                        assert (u, v) in {(15, 10), (15, 12), (12, y)}
                if load == "paid":
                    assert local[y] == [(True, 12, bits)]
                    assert paid[15, 12, bits & 1] == paid[25, 12, bits & 2] == 1
                else:
                    assert y not in local


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    new = json.loads(gzip.decompress((HERE / "books.json.gz").read_bytes()))
    old = json.loads(gzip.decompress((HERE.parent / "books.json.gz").read_bytes()))[
        "collars"
    ]["2"]
    assert set(new) == {"3", "4"}
    for row in new.values():
        check(row, old)
    for name in ("primary", *map(str, range(4))):

        def part(w):
            return new[w][name] if name == "primary" else new[w]["lamps"][name]

        assert part("3")["rows"] == part("4")["rows"]
    print(
        "Two-ended crossed response, all 528 price checks, 48 tag controls and 16 restoration bids agree."
    )
    print(
        "Y receives both bits on its first receipt. Two late bids buy Y's response; three restore all working capacity."
    )
