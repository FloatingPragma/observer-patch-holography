"""Test separation and crossing dates from A and two early issue reports."""

from collections import Counter
from itertools import groupby
from gzip import decompress
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
SAFE = run_path(str(HERE / "safe.py"))
F = run_path(str(HERE.parent / "future.py"))
R = F["R"]
ROWS = F["P"]["M"]["rows"]


def intake(tape, slots, returns):
    """One symbol for each nonempty intake at A through a given X return."""
    labels = {slots[0]: 1, slots[12]: 2}
    trace = []
    n = 0
    for incoming, group in groupby(tape, lambda v: v >= 3):
        if incoming:
            marks = [labels[v] for v in group]
            assert len(set(marks)) == len(marks)
            trace.append(sum(marks))
            n += 1 in marks
            if n == returns:
                return trace
    raise AssertionError("short A book")


def possibilities(d, ax, trace):
    """Enumerate all ten hidden initial doors. Leave the first report at 10 open."""
    a, x = ax
    order = d[0][x:] + d[0][:x]
    target = 265 + (order.index(3) < order.index(1))
    result = Counter()
    end = 0

    # The first payment from 12 to A is the origin for this calculation.
    # At that payment 12 just used its door to A. At the following intake
    # 13 supplies its next unit, possibly accompanied by a return from A.
    hands = [x, a] + [-1] * 10 + [(d[12].index(1) + 1) % 3]
    assert trace[0] == 2
    stock = [0, 1] + [0] * 13
    odd = (1, 2, 3, 7, 9)
    even = (12, 0, 4, 5, 6, 8, 10, 11)

    def visit(
        h,
        q,
        step,
        n,
        marks,
        pending,
        overlap,
        sent,
        pairs,
        first,
        common,
        suffix,
        ytrace,
    ):
        nonlocal end
        while step < 2 * 7990:
            service = odd if step % 2 == 0 else even
            unknown = next((i for i in service if q[i] and h[i] < 0), None)
            if unknown is not None:
                # Branch only when an unknown first door is about to be used.
                for k in range(3):
                    more = h.copy()
                    more[unknown] = k
                    visit(
                        more,
                        q.copy(),
                        step,
                        n,
                        marks,
                        pending,
                        overlap,
                        sent,
                        pairs,
                        k if unknown == 10 else first,
                        common,
                        suffix,
                        ytrace,
                    )
                return
            busy = pending
            for i in service:
                if not q[i]:
                    continue
                count, q[i] = q[i], 0
                assert 1 <= count <= 3
                if i == 3 and len(ytrace) < 3 and sent > len(ytrace):
                    ytrace += (h[3],)
                if i == 3 and sent >= target:
                    pairs += count
                for _ in range(count):
                    j = d[i][h[i]]
                    h[i] = (h[i] + 1) % 3
                    q[j] += 1
                    if i == 1 and j == 0:
                        # A is first in the lane. Separate the old downstream stock.
                        assert busy == sum(q[:12]) - 1
                        overlap |= busy > 0
                        pending += 1
                    if i == 0 and j == 3:
                        sent += 1
                    if j == 1:
                        marks += 1 if i == 0 else 2
                    if i not in (1, 12) and j in (1, 14):
                        pending -= 1
            if service is odd:
                q[12] += 1
            elif marks:
                if n < len(trace):
                    if marks != trace[n]:
                        return
                    n += 1
                    if n == len(trace):
                        assert first >= 0 and len(ytrace) == 3
                elif common < 124:
                    # Predict later groups as a control. No later input is consulted.
                    suffix += bytes([marks])
                    common += marks & 1
                marks = 0
            step += 1
            if pairs >= 216:
                assert n == len(trace) and common == 124
                result[first, overlap, suffix, ytrace[2]] += 3 ** h.count(-1)
                end = max(end, (step + 1) // 2)
                return
        raise AssertionError("terminal supply could lapse")

    visit(hands, stock, 0, 1, 0, 0, False, 0, 0, -1, 53, b"", ())
    return result, end


def y_report(tape, payer):
    count = 0
    for k in tape:
        if k == payer:
            count += 1
        elif count == 3 and k < 3:
            return k
    raise AssertionError("missing third reply")


def offset(d, x):
    order = d[0][x:] + d[0][:x]
    return int(order.index(3) < order.index(1))


def analyse(d, first, trace):
    answers = {}
    end = 0
    for x in range(3):
        candidates, last = possibilities(d, (first, x), trace)
        end = max(end, last)
        for (bit, bad, m, report), count in candidates.items():
            answers[x, bit, bad, m, report] = count
    assert answers
    return answers, end


def decide(d, answers, door, report, exact):
    # Do not use X's first door or any later return to make either decision.
    admitted = [
        (bad, offset(d, x), b)
        for x, flag, bad, _, b in answers
        if (door == flag if exact else (door == 0) == (flag == 0))
    ]
    assert admitted
    if len({bad for bad, _, _ in admitted}) > 1:
        return "uncertain", None
    if admitted[0][0]:
        return "overlap", None
    dates = {
        j
        for _, j, b in admitted
        if (b == report if exact else (b == 2) == (report == 2))
    }
    assert dates
    if len(dates) > 1:
        return "undated", None
    return "clear", dates.pop()


def compare(row, lookup, shift):
    d, slots = R["contacts"](row, 1)
    a, y = (bytes.fromhex(row["words"][v]) for v in (1, 3))
    arrivals = [k for k, v in enumerate(y) if v == slots[3][0]]
    score = Counter()
    for n, key, _, _ in SAFE["local"](a, d[1].index(0), slots[1][0]):
        if key not in lookup:
            score["missing"] += 1
            continue
        at = arrivals[n - 1 + shift]
        expected = bytes(v for p in lookup[key][1] for v in (slots[3][p // 3], p % 3))
        assert len(expected) == 432
        score["right" if y[at : at + 432] == expected else "wrong"] += 1
    assert score.total() == 213
    return score


def check():
    bases = {
        (r["level"], r["priority"]): r for r in ROWS("busy.json.gz") if r["depth"] == 2
    }
    tests = {}
    accepted = Counter()
    scores = Counter()
    refined = Counter()
    undecided = set()
    mixed = {}
    latest = 0
    lookup = {}
    for n in (2, 202):
        d, _ = R["contacts"](bases[n, False], 1)
        tree = [[v if v < 12 else -1 for v in line] for line in d[:12]]
        lookup[n] = SAFE["C"]["build"](tree)[0]
    held = json.loads(decompress((HERE / "held.json.gz").read_bytes()))
    released = (
        [r | {"seed": 1477} for r in bases.values()] + ROWS("balance.json.gz") + held
    )
    cases = set()
    for case in released:
        if case["depth"] != 2:
            continue
        level, priority, seed = case["level"], case["priority"], case["seed"]
        assert (level, priority, seed) not in cases
        cases.add((level, priority, seed))
        new = seed >= 1494
        row = bases[level, priority] | case
        d, slots = R["contacts"](row, 1)
        assert row["stock"] == [1] * 13 + [24001]
        assert {i for i, v in enumerate(row["sites"]) if v % 2} == {1, 2, 3, 7, 9, 13}
        a = bytes.fromhex(row["words"][1])
        first = next(v for v in a if v < 3)
        trace = intake(a, slots[1], 53)
        door = next(v for v in bytes.fromhex(row["words"][10]) if v < 3)
        report = y_report(bytes.fromhex(row["words"][3]), slots[3][0])
        key = level, seed
        data = d, first, trace, door, report
        if key in tests:
            previous, answers, end = tests[key]
            assert previous == data
        else:
            answers, end = analyse(d, first, trace)
            tests[key] = data, answers, end
        latest = max(latest, end)
        verdict, shift = decide(d, answers, door, report, False)
        accepted[new, verdict] += 1
        if shift is not None:
            scores[new] += compare(row, lookup[level], shift)["right"]
        v, s = decide(d, answers, door, report, True)
        assert v in ("clear", "overlap")
        if verdict in ("uncertain", "undated"):
            undecided.add((key, verdict))
        else:
            assert (v, s) == (verdict, shift)
        if s is not None:
            refined[new] += compare(row, lookup[level], s)["right"]
        # Now disclose the downstream records, including X's first door.
        tapes = [bytes.fromhex(w) for w in row["words"]]
        x = next(v for v in tapes[0] if v < 3)
        assert x == row["first"][0]
        serial = F["separated"](tapes, d, slots, require_root=False)
        entries = []
        R["settle"](
            row, (d, slots), [0] * 13 + [24000], row["first"], 0, tapes, 1, entries
        )
        clear = not any(entries)
        assert serial == (clear or key == (202, 1508))
        if key == (202, 1508):
            assert [(i + 1, w) for i, w in enumerate(entries) if w] == [
                (143, 1),
                (485, 1),
                (827, 1),
                (1169, 1),
            ]
            assert compare(row, lookup[level], offset(d, x)) == {"right": 213}
        assert clear == (v == "clear")
        if clear:
            assert offset(d, x) == s
        longer = intake(a, slots[1], 124)
        assert longer[: len(trace)] == trace
        suffix = bytes(longer[len(trace) :])
        assert (x, door, not clear, suffix, report) in answers
        if new:
            continue
        # How many returns would A need with the first X door supplied?
        known = Counter()
        for (u, flag, bad, pred, b), weight in answers.items():
            if u != x:
                continue
            m = 53
            for aa, bb in zip(pred, suffix):
                if aa != bb:
                    break
                m += aa & 1
            known[flag, bad, m, b] += weight
        assert {bad for flag, bad, _, _ in known if (flag == 0) == (door == 0)} == {
            not clear
        }
        assert {bad for _, bad, m, _ in known if m == 124} == {not clear}
        rivals = [(v, m) for (_, bad, m, _), v in known.items() if bad == clear]
        if rivals:
            mixed[key] = (
                sum(known.values()),
                sum(n for n, _ in rivals),
                max(m for _, m in rivals),
            )
    assert mixed == {
        (202, 1482): (3, 1, 89),
        (202, 1485): (4, 2, 54),
        (202, 1487): (8, 5, 123),
    }
    assert cases == {
        (n, p, s) for n in (2, 202) for p in (False, True) for s in range(1477, 1510)
    }
    assert accepted == {
        (False, "clear"): 64,
        (False, "overlap"): 4,
        (True, "clear"): 46,
        (True, "overlap"): 12,
        (True, "uncertain"): 4,
        (True, "undated"): 2,
    }
    assert undecided == {
        ((2, 1506), "undated"),
        ((202, 1495), "uncertain"),
        ((202, 1502), "uncertain"),
    }
    assert scores == {False: 13632, True: 9798}
    assert refined == {False: 13632, True: 10224}
    assert latest == 5963
    print(
        "Two bits",
        accepted,
        "Forecasts",
        scores,
        "Full doors",
        refined,
        "Latest bound",
        latest,
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
