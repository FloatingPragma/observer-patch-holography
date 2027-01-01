"""Check four preparations against the complete distinguishable records at 0."""

from collections import Counter
from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
A = run_path(str(HERE / "acquire.py"))
T = A["T"]
L = T["L"]
P = T["P"]
PLANS = A["QUESTIONS"] + A["MORE"]


def book(path, digest):
    raw = decompress(path.read_bytes())
    assert sha256(raw).hexdigest() == digest
    return json.loads(raw)


def observe(row, initial, trial, plan):
    # Independent ledger. Allow grants at the end of an intake or an issue.
    near, priority = L["AUDIT"]["network"](row)
    w = list(map(bytes.fromhex, trial["words"]))
    index = [0] * 22
    start, *later = plan
    assert start[0] == 0
    grants = dict(later)
    funds = [start[1]] + [0] * 22
    hands = list(initial)
    lane = 0
    while any(funds[:-1]):
        incoming = {}
        for i, u in enumerate(row["ids"]):
            if u % 2 != lane:
                continue
            for _ in range(min(3, funds[i])):
                a = hands[i]
                assert w[i][index[i]] == a
                index[i] += 1
                hands[i] = (a + 1) % 3
                funds[i] -= 1
                v = near[i][a]
                funds[v] += 1
                if v < 22:
                    incoming.setdefault(v, []).append(3 + priority[v].index(i))
        for i, receipts in incoming.items():
            n = index[i]
            index[i] += len(receipts)
            assert w[i][n : index[i]] == bytes(sorted(receipts))
        funds[0] += grants.pop(index[0], 0)
        lane = 1 - lane
    assert (
        not grants
        and index == list(map(len, w))
        and funds[-1] == sum(n for _, n in plan)
    )
    return tuple(hands)


def classes(panel):
    groups = {}
    for code, t in enumerate(panel):
        label = (
            t["words"][0],
            tuple(t["marks"]),
            json.dumps(t["report"], sort_keys=True),
        )
        groups.setdefault(label, []).append(code)
    return tuple(tuple(s) for s in groups.values())


def check():
    L["check"]()
    old = [r for r in json.loads(decompress(L["PATH"].read_bytes())) if r["key"] == "A"]
    records = book(
        A["ARCHIVE"], "1f987f231acbf90f7e0ffb00e13a0133bf3e3cff3f0c2341f6516ca08b794756"
    )
    later = book(
        A["FOLLOW"], "29eb9c0d83e8060c1f79315fb56555f9d12f6d225e93f0d60e163fbec98fdf81"
    )
    both = ((0,), (1,), (2,), (3,))
    x = ((0, 1), (2, 3))
    y = ((0, 2), (1, 3))
    same = ((0, 1, 2, 3),)
    expected = (
        x,
        y,
        ((0,), (1, 3), (2,)),
        both,
        same,
        y,
        x,
        same,
        ((0, 1, 2), (3,)),
        same,
        same,
    )
    readings = {}
    for rev, row, tests, further in zip(
        (False, True), old, records, later, strict=True
    ):
        assert row["reverse"] == rev
        audit = L["AUDIT"]["ledger"]
        base, _ = audit(
            row,
            row["first"],
            list(map(bytes.fromhex, row["words"])),
            {21: 80000},
            Counter(P["OFFERS"]["A"]),
            row["at"],
        )
        assert len(bytes.fromhex(row["words"][0])) == 87706
        total = []
        for code, (sites, t, f) in enumerate(
            zip(A["SITES"], tests, further, strict=True)
        ):
            assert t["sites"] == list(sites)
            assert t["prep"][0] == "" and t["start"] == tests[0]["start"]
            initial, _ = audit(
                row,
                base,
                list(map(bytes.fromhex, t["prep"])),
                Counter(row["ids"].index(i) for i in sites),
                {},
                {},
            )
            trials = t["separate"] + f
            ends = [
                observe(row, initial, v, plan)
                for v, plan in zip(trials, PLANS, strict=True)
            ]
            assert len(set(ends[:4])) == 1
            total.append(trials)
            words = [bytes.fromhex(v["words"][0]) for v in trials]
            for w in words[:4]:
                assert [w.count(i) for i in range(6)] == (
                    [2, 2, 1, 0, 1, 1] if rev else [2, 2, 1, 1, 1, 0]
                )
            assert len(words[4]) == 5
            # A single unit, then waiting for a new entry, has no
            # preparation-dependent branch at any observed prefix.
            assert all(w[:i] == words[4][:i] for i, w in enumerate(words[6:], 1))

            def bit(w, i):
                return int(w[i - 1] >= 3)

            left, right = divmod(code, 2)
            assert bit(words[0], 2) == bit(words[6], 2) == bit(words[3], 2) == left
            assert bit(words[1], 5) == bit(words[5], 4) == bit(words[3], 5) == right
            assert int(words[8][3] >= 3) == (left & right)
            # Compare two original questions in order on the same bank.
            h = ends[0]
            for i, w in zip(T["schedule"](row, cost=3), t["turns"], strict=True):
                h, _ = audit(row, h, list(map(bytes.fromhex, w)), {i: 1}, {}, {})
            assert h == initial
            second = t["second"]
            observe(row, h, second, PLANS[1])
            assert second["words"] == trials[1]["words"]
            assert second["marks"] == [v + 5 for v in trials[1]["marks"]]
            readings[rev, code] = words
        actual = tuple(classes(group) for group in zip(*total, strict=True))
        assert actual == expected
        print(rev, actual)
    return readings


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    check()
