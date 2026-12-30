"""Compare signed prices and assess the entire set of paid marginal door responses."""

from collections import Counter
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
BASE = run_path(str(HERE.parent / "read.py"))
METER = BASE["METER"]
GET = BASE["GET"]


def door_work(book):
    counts = Counter()
    for k, raw in book.items():
        for b in bytes.fromhex(raw):
            op = b % 8
            if op < 3:
                counts[int(k), op] += 1
    return counts


def subtract(first, second):
    return {
        key: first[key] - second[key]
        for key in first.keys() | second.keys()
        if first[key] != second[key]
    }


def responses(snap, edge, chart):
    zero = door_work(snap["arms"]["zero"]["book"])
    actual = {s: subtract(door_work(snap["arms"][str(s)]["book"]), zero) for s in edge}
    frame = METER["price"](snap, edge, chart)
    ds = METER["LIVE"]["METER"]["calibration"](frame, edge, chart)[96]
    return ds[edge], actual


def difference(curr, ref, watch):
    return [
        sum(
            curr[s].get(k, 0) != ref[s].get(k, 0)
            for k in curr[s].keys() | ref[s].keys()
            if watch is None or k[0] in watch
        )
        for s in curr
    ]


def main():
    old = GET(HERE.parent / "books.json.gz")["14"]
    panels = GET(HERE / "books.json.gz")
    assert panels["14"] == panels["18"]
    box = panels["14"]
    prior = GET(METER["LEGS"] / "books.json.gz")["14"]
    source = prior["trials"]["C3"]
    case = next(c for h, c in source["continuation"].items() if int(h) != 12)
    x, y, z = case["stations"]
    for label, edge, target in (("XY", (x, y), "XY"), ("YZ", (y, z), "six")):
        oldsnap = old["experiments"][target][label]
        snap = box["prices"][label]
        free = old["experiments"]["flight"][label]
        assert all(
            snap[k] == free[k] for k in ("prefix", "bids", "motor_turns", "watched")
        )
        assert snap["bids"] == oldsnap["bids"] == source["opening_bids"]
        assert all(str(s) not in snap["prefix"] for s in prior["sources"])
        assert snap["samples"]["zero"] == free["arms"]
        assert BASE["endpoints"](
            {"words": snap["prefix"]}, box["roster"], edge, source["formation"]
        ) == BASE["endpoints"](
            {"words": oldsnap["prefix"]}, old["roster"], edge, source["formation"]
        )
        refprice, ref = responses(oldsnap, edge, old["roster"])
        assert refprice * 288 == 190
        programmes = ("zero", "four", "five", "six", "other")
        expected_numerators = (
            (192, 191, 190, 192, 189) if label == "XY" else (191, 192, 190, 192, 190)
        )
        for code, expected in zip(programmes, expected_numerators, strict=True):
            current = {**snap, "arms": snap["samples"][code]}
            for b in current["arms"].values():
                METER["retirement"](current, b, case, box["roster"])
            paid, now = responses(current, edge, box["roster"])
            watched = difference(now, ref, set(snap["watched"]))
            global_counts = difference(now, ref, None)
            print(label, code, paid * 288, watched, global_counts)
            assert paid * 288 == expected
            if code == "five":
                assert paid == refprice and now == ref
                # Retrospective gross-count cross-check. At receipt the early
                # funded pulse has already used two additional outgoing doors.
                first = door_work(snap["prefix"])
                second = door_work(oldsnap["prefix"])
                assert (
                    sum(first[k] != second[k] for k in first.keys() | second.keys())
                    == 2
                )
                totals = []
                for who in ("zero", *map(str, edge)):
                    a = first + door_work(current["arms"][who]["book"])
                    b = second + door_work(oldsnap["arms"][who]["book"])
                    assert a == b
                    totals.append(a.total())
                assert totals == (
                    [146, 3550, 3811] if label == "XY" else [152, 3868, 3669]
                )
            else:
                assert min(watched) > 0 and min(global_counts) > 0
                if code == "other" and label == "YZ":
                    assert watched == [9, 3] and global_counts == [65, 49]


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
