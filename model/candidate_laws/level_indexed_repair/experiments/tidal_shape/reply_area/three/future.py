"""Use the 156 payer bits at X to predict the next crossing and Y's following word."""

from bisect import bisect_right
from collections import Counter
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
P = run_path(str(HERE / "phases.py"))
R = P["R"]
O_TREE = P["ORBITS"]


def learn(d, slots):
    contacts = [[i if i < 12 else -1 for i in a] for a in d[:12]]
    remaining = O_TREE["openings"](contacts)
    predictions, short = {}, {}
    ambiguous = False
    for _ in range(126):
        u = start = next(iter(remaining))
        states = []
        for _ in range(865):
            remaining.remove(u)
            states.append(u)
            u = O_TREE["advance"](contacts, u, 1)
        assert u == start
        w = P["words"](states, d, slots)
        x, y = w[0], w[3]
        bits = bytes(v == slots[0][1] for v in x[::2])
        sent = [i for i, v in enumerate(x[1::2]) if d[0][v] == 3]
        heard = [i for i, v in enumerate(y[::2]) if v == slots[3][0]]
        assert len(sent) == len(heard) == 161
        for i in range(483):
            j = bisect_right(sent, i) % len(sent)
            lag = (sent[j] - i) % 483
            k = 2 * heard[j]
            expected = (lag, y[k:] + y[:k])
            assert 1 <= lag <= 3
            a = (bits + bits)[i + 483 - 155 : i + 484]
            assert len(a) == 156
            assert predictions.setdefault(a, expected) == expected
            b = (x + x)[2 * (i + 483 - 154) : 2 * (i + 484)]
            ambiguous |= short.setdefault(b, expected[1][1]) != expected[1][1]
    assert not remaining and ambiguous
    return predictions


def separated(tapes, d, slots, require_root=True):
    """Erase the feeder and position 1. Read only the eleven signed books."""
    side = [0, *range(2, 12)]
    choices = {i: next(v for v in tapes[i] if v < 3) for i in side}
    last = {i: d[i][(choices[i] - 1) % 3] for i in side}
    if require_root and any(last.get(v) == i for i, v in last.items()):
        return False
    replay = {i: bytearray() for i in side}
    for _ in range(tapes[0].count(slots[0][1])):
        parent, i = 1, 0
        while i in replay:
            k = choices[i]
            replay[i].extend((slots[i][parent], k))
            choices[i] = (k + 1) % 3
            parent, i = i, d[i][k]
    return all(replay[i] == tapes[i] for i in side)


def windows(x, y, d, slots, lookup):
    issues = [i for i, v in enumerate(x) if v < 3]
    receipts = [i for i, v in enumerate(x) if v >= 3]
    hints = bytes(x[i] == slots[0][1] for i in receipts)
    sent = [i for i in issues if d[0][x[i]] == 3]
    heard = [i for i, v in enumerate(y) if v == slots[3][0]]
    assert len(sent) == len(heard)
    for idx in range(155, 795):
        end = issues[idx]
        n = bisect_right(receipts, end)
        assert n >= 156
        bits = hints[n - 156 : n]
        clean = all(
            (v >= 3) == (i % 2 == 0) for i, v in enumerate(x[end - 311 : end + 1])
        )
        assert end >= 311
        j = bisect_right(sent, end)
        if j + 1 >= len(heard) or heard[j + 1] + 432 > len(y):
            yield clean, "incomplete", None
            continue
        if bits not in lookup:
            yield clean, "absent", None
            continue
        lag, word = lookup[bits]
        time_ok = bisect_right(receipts, sent[j]) - n == lag
        y_ok = y[heard[j] : heard[j] + 432] == word
        shift_ok = y[heard[j + 1] : heard[j + 1] + 432] == word
        detail = (
            idx + 1,
            n,
            j + 1,
            lag,
            bisect_right(receipts, sent[j]) - n,
            word[:2],
            y[heard[j] : heard[j] + 2],
        )
        yield clean, (time_ok, y_ok, shift_ok), detail


def score(row, lookup):
    d, slots = R["contacts"](row, 1)
    tapes = [bytes.fromhex(b) for b in row["words"]]
    m = (9000, 24000, 63000, 160000)[row["depth"] - 1]
    budget = [0] * (len(d) - 1) + [m]
    assert row["stock"] == [x + 1 for x in budget]
    crossed = []
    _, _, entries, overlap = R["settle"](
        row, (d, slots), budget, row["first"], 0, tapes, 1, crossed
    )
    assert entries == tapes[1].count(slots[1][12])
    x, y = tapes[0], tapes[3]
    assert x.count(slots[0][1]) == len(crossed)
    ok = separated(tapes, d, slots)
    assert ok == (row["depth"] > 1)
    assert sum(bool(v) for v in crossed) == (
        0 if row["depth"] > 1 else (319 if row["level"] == 2 else 352)
    )
    print(
        "downstream",
        row["level"],
        row["priority"],
        row["depth"],
        len(crossed),
        sum(bool(v) for v in crossed),
    )
    results = Counter()
    on_hand = Counter()
    for clean, outcome, detail in windows(x, y, d, slots, lookup):
        if detail is None:
            results[clean, outcome] += 1
            continue
        issue, n, j, lag, wait, pred, got = detail
        on_hand[n - issue] += 1
        time_ok, y_ok, shift_ok = outcome
        if not time_ok or not y_ok:
            assert (issue, n, j) in [(353, 354, 118), (374, 375, 125)]
            assert lag == 3 and n == issue + 1 and wait == 0
            assert pred[1] != got[1]
            print("wrong", detail)
        results[clean, time_ok, y_ok, shift_ok] += 1
    if row["depth"] > 1:
        assert on_hand == {0: 640}
    elif row["level"] == 2 and not row["priority"]:
        assert on_hand == {0: 42, 1: 2}
    else:
        assert not on_hand
    return entries, overlap, results


def check():
    records = P["M"]["rows"]("busy.json.gz")
    assert len(records) == 16
    for base in P["M"]["rows"]("moved.json.gz"):
        level, priority = base["level"], base["priority"]
        d, slots = R["contacts"](base, 1)
        lookup = learn(d, slots)
        assert len(lookup) == 27048
        rows = [r for r in records if r["level"] == level and r["priority"] == priority]
        assert sorted(r["depth"] for r in rows) == [1, 2, 3, 4]
        for row in rows:
            for field in ("sites", "first"):
                assert row[field] == base[field][: 12 + row["depth"]]
            assert row["doors"][:12] == base["doors"][:12] or all(
                [j if j in row["sites"] else row["sink"] for j in base["doors"][i]]
                == row["doors"][i]
                for i in range(12)
            )
            assert row["incoming"][:12] == base["incoming"][:12]
            a, b, c = score(row, lookup)
            print(level, priority, row["depth"], a, b, c, flush=True)
            assert c.total() == 640
            depth = row["depth"]
            totals = {
                2: [(3456, 2870), (3523, 650), (3532, 0), (3427, 0)],
                202: [(3456, 2871), (3523, 588), (3533, 4), (3427, 0)],
            }
            assert (a, b) == totals[level][depth - 1]
            if depth > 1:
                assert c == {(True, True, True, False): 640}
            elif level == 2 and not priority:
                assert c == {
                    (False, "absent"): 596,
                    (False, True, True, False): 42,
                    (False, False, False, True): 2,
                }
            else:
                assert c == {(False, "absent"): 640}


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
