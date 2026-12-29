"""Trace the actual launch and reply ancestries and read only the named observers' dates."""

from collections import Counter
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
EXT = next(p for p in HERE.parents if p.name == "exterior")
ordered = run_path(str(EXT / "read.py"))["ordered_tickets"]
parent = run_path(str(HERE.parents[1] / "carrier/read.py"))


def load(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def observe(s, anchor, target, chart, source, arm):
    local, _, marks = ordered(s["words"], chart)
    opening = s["opening"]

    def clock(h, t):
        before = local[h][: local[h].index(t) + 1]
        return opening[str(h)][0] + sum(e[1] == h for e in before)

    def first(h, bit):
        return next((e for e in local.get(h, []) if e[1] == h and marks[e] & bit), None)

    def path(end, origin, bit):
        route = [end]
        while route[-1][0] != origin:
            payer = route[-1][0]
            arrived = first(payer, bit)
            assert arrived and local[payer].index(arrived) < local[payer].index(
                route[-1]
            )
            route.append(arrived)
        return list(reversed(route))

    for h, prior in opening.items():
        assert s["last"][h] == prior[0] + sum(
            t[1] == int(h) for t in local.get(int(h), [])
        )
    timed = s["coupon"] is not None
    if timed:
        emission = (27, 20, 1)
        assert anchor == 27 and emission in local[27] and emission in local[20]
        joined = local[20].index(emission)
        assert joined < s["coupon"] and all(
            t[1] == 20 for t in local[20][joined : s["coupon"]]
        )
        assert not marks[emission] & 24
    receive = emission if timed and target == 20 else first(target, 8)
    reply = first(anchor, 16)
    assert s["returned"] == (reply is not None) and (s["heard"] is not None) == (
        receive is not None
    )
    if not reply:
        return None
    assert receive and s["armed"]
    if timed:
        outward = [emission]
        if target != 20:
            outward.extend(path(receive, 20, 8))
            assert local[20].index(outward[1]) >= s["coupon"]
    else:
        outward = path(receive, anchor, 8)
    inward = path(reply, target, 16)
    assert all(not marks[t] & 16 for t in outward) and all(
        marks[t] & 24 == 24 for t in inward
    )
    target_date = clock(target, receive)
    turn_date = clock(target, inward[0])
    before = local[target][: local[target].index(receive)]
    left_before_any = bool(before and before[0][0] == target)
    assert target_date <= s["heard"] <= s["armed"][0] <= turn_date
    # There is no reflecting reply before the cut where the second seal was attached.
    assert (
        sum(
            1 for t in local[target][: local[target].index(inward[0])] if t[0] == target
        )
        + opening[str(target)][1]
        >= s["armed"][1]
    )
    start = clock(anchor, outward[0])
    end = clock(anchor, reply)
    vacant = [source[1]] if arm == "B3" else [source[0]] if arm == "C3" else source
    preserved = all(s["last"][str(h)] == opening[str(h)][0] for h in vacant)
    return dict(
        ticks=(start, end),
        duration=end - start,
        turn=turn_date - target_date,
        local_first=left_before_any,
        paid_before=sum(t[0] == target for t in before),
        turn_issues=sum(
            t[0] == target
            for t in local[target][
                local[target].index(receive) + 1 : local[target].index(inward[0])
            ]
        ),
        preserved=preserved,
        legs=(outward, inward),
    )


def measure():
    data = load(HERE / "books.json.gz")
    raw = load(HERE.parent / "books.json.gz")
    source = data["sources"]
    out = {}
    ordinary = Counter()
    deposits = set()
    for name, shots in data["rows"].items():
        arm, guide, caller = name.split("/")
        original = raw["rows"][name]
        for i, trial in enumerate(shots):
            target = trial["target"]
            if i:
                old = shots[i - 1]["target"]
                ((u, v, _),) = parent["flight"](
                    old, dict(words=original[i]["leg"], loss=0), raw["roster"], []
                )
                assert (u, v) == (old, target)
            else:
                assert target == int(caller)
            price = parent["price"](target, trial["quote"], data["roster"])
            assert price in (0, 1)
            if arm == "B3" and guide == "0":
                assert price == 0
            for key, s in trial["shots"].items():
                anchor, n, amount, delay = map(int, key.split("/")[:4])
                assert anchor != target
                answer = observe(s, anchor, target, data["roster"], source, arm)
                out[name, i, key] = answer
                if {"parked", "released"}.intersection(key.split("/")):
                    continue
                ordinary["shots"] += 1
                if price == 0:
                    ordinary["payable"] += 1
                    if s["heard"] is not None:
                        # observe matched this arrival, even if no echo returned.
                        word = bytes.fromhex(s["words"][str(target)])[0]
                        assert word % 8 < 3
                        ordinary["issued before query"] += 1
                    if answer is not None:
                        ordinary["payable echoes"] += 1
                        ordinary["source preserved"] += answer["preserved"]
                elif s["heard"] is not None:
                    assert target == 124 and answer and answer["paid_before"] == 0
                    assert not answer["preserved"] and answer["ticks"] == (0, 12)
                    assert answer["legs"] == (
                        [(27, 10, 1), (10, 101, 1), (101, 124, 1)],
                        [(124, 115, 1), (115, 20, 2), (20, 27, 4)],
                    )
                    deposits.add((name, i, key))
    assert ordinary == {
        "shots": 366,
        "payable": 342,
        "issued before query": 320,
        "payable echoes": 266,
        "source preserved": 109,
    }
    assert deposits == {(f"{arm}/0/20", 2, "27/12/6/0") for arm in ("C3", "blank")}
    print(
        "Ordinary shots: all 320 reached payable targets issued before the query; "
        "109 echoes preserved the source. Two replies came from the captured deposit at 124."
    )
    return out


def report(out):
    expected = {
        "B3/0/20": {
            "ordinary": [(1, 3), (1, 6), (2, 4)],
            "released": [(3, 4), (3, 6), (3, 4)],
            "parked": [(2, 3), (2, 6), (2, 3)],
        },
        "B3/0/23": {
            "ordinary": [(1, 6), (1, 3), (1, 6)],
            "released": [(2, 6), (2, 3), (2, 6)],
            "parked": [(2, 3), (2, 3), (2, 6)],
        },
        "B3/115/20": {"ordinary": [(1, 3), (1, 7), (2, 4)]},
        "B3/115/23": {"ordinary": [(1, 6), (1, 3), (1, 7)]},
    }

    def series(name, key):
        return [out.get((name, i, key)) for i in range(3)]

    for name, modes in expected.items():
        for mode, dates in modes.items():
            rows = series(name, f"27/6/2/0/{mode}/coupon")
            assert [s["ticks"] for s in rows] == dates
            assert all(s["turn"] == 0 and s["preserved"] for s in rows)
            for row in rows:
                assert row["legs"][0][0] == (27, 20, 1)
                assert row["local_first"] == (mode != "parked")
                assert (row["paid_before"] == 0) == (mode == "parked")
            print(name, mode, "matched issue-to-echo dates at 27", dates)
    parked = series("B3/0/23", "27/6/2/0/parked/coupon")
    for i, last, issues in ((0, 1, 0), (2, 2, 2)):
        go, back = parked[i]["legs"]
        assert [(u, v) for u, v, _ in go + back] == [
            (27, 20),
            (20, 23),
            (23, 20),
            (20, 27),
        ]
        assert back[-1] == (20, 27, last) and parked[i]["turn_issues"] == issues
    missing = series("B3/0/23", "27/2/2/0")
    assert [s is None for s in missing] == [True, False, True]
    for k in ("27/6/2/0", "27/6/6/0"):
        for name in ("B3/0/20", "B3/0/23"):
            assert [s["ticks"] for s in series(name, k)] == expected[name]["ordinary"]
    assert [s["duration"] for s in series("B3/0/23", "27/6/6/1")] == [5, 3, 5]
    for name in ("C3/0/20", "blank/0/20"):
        s = series(name, "27/6/2/0")
        assert [r["duration"] if r else None for r in s] == [2, 5, None]
        wide = series(name, "27/12/6/0")
        assert [r["duration"] for r in wide] == [2, 5, 12] and not any(
            r["preserved"] for r in wide
        )
    for name in ("B3/0/20", "B3/0/23"):
        direct = series(name, "25/6/6/0")
        assert all(s["ticks"] == (2, 7) and not s["preserved"] for s in direct)
    print(
        f"Checked {len(out)} programmes; {sum(r is not None for r in out.values())} returned both seals."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    report(measure())
