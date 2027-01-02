"""Reconstruct signed posting order, reports, optional bids and full clearance."""

from collections import Counter
from gzip import decompress
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE.parent / "read.py"))
X, V, D = R["X"], R["V"], R["D"]
RETURN = [*range(6, 10), *range(12, 20)]
PREPS = ((34,), (37,), (34, 37), (37, 34))
BUDGETS = ((240, 240), (402, 240), (240, 402))
WINDOWS = (0, 3, 9)
ALARM = "---+-+-++--++--++"


def archive():
    raw = decompress((HERE / "records.json.gz").read_bytes())
    assert (
        sha256(raw).hexdigest()
        == "4cd5a92a3ed62a5ab212c227ce050010f7651268ce97b4c0dcdf387aae0bcdd8"
    )
    return json.loads(raw)


def signs(book, v):
    return "".join(
        "+" if x >= 251 else "-" for x in bytes.fromhex(book.get(str(v), ""))
    )


def pulses(rows):
    return [
        (t, n)
        for (_, a, _), (_, b, _), (t, c, n) in zip(rows, rows[1:], rows[2:])
        if c - b == 5 or (b - a, c - b) == (4, 3)
    ]


def replay(h, s, lane, one, zero, start, data):
    _, trigger, reports, gate, pages, finish, probe = data
    original = h
    sent = seen = 0
    marks = []
    admitted = False
    # Each nonzero loaded source pays all available surplus up to three.
    h = h.copy()
    stock = [0] * 38
    stock[1] = one
    credits = 0
    loaded = False
    out = [bytearray() for _ in V]
    while any(stock):
        incoming = {}
        for u in range(lane, 38, 2):
            for _ in range(min(stock[u], 3)):
                sent += u == 18
                d = h[u]
                stock[u] -= 1
                h[u] = (d + 1) % 3
                out[u].append(248 + d)
                v = D[u][d]
                if v < 38:
                    incoming.setdefault(v, set()).add(u)
        for v, payers in incoming.items():
            stock[v] += len(payers)
            out[v].extend(251 + j for j, u in enumerate(s[v]) if u in payers)
        credits += len(incoming.get(0, ()))
        if credits >= 2 and not loaded:
            assert trigger == credits
            stock[0] += zero
            loaded = True
        seen += len(incoming.get(11, ()))
        if not admitted and 11 in incoming.get(18, ()):
            marks.append([sent, seen, len(incoming[18])])
            if gate is not None and len(marks) == len(reports):
                assert gate == [start[v] + len(out[v]) for v in V]
                stock[18] += 1
                admitted = True
        lane ^= 1
    assert loaded and pages == {str(v): x.hex() for v, x in enumerate(out) if x}
    assert marks == reports and admitted == (gate is not None)
    restore = [v for v in RETURN if v != 18 or not admitted]
    end, lane, words = X["replay"](h, s, restore, lane)
    assert end == original and words == finish
    assert (
        X["replay"](end, s, [26], lane)[2] == probe == X["replay"](original, s, [26])[2]
    )
    return tuple(
        Counter(bytes.fromhex(pages[str(v)] + finish.get(str(v), ""))) for v in V
    )


def check_trial(p, k, delay, data, baseline, start):
    _, _, reports, gate, pages, finish, _ = data
    first = 120 + 12 * k
    reference = baseline[2]
    expected = []
    if 37 in p:
        expected.append((first + 1, 1))
    if 34 in p:
        expected.append((first + 7, 3))
    assert [(t, n) for t, n in pulses(reference) if first <= t < first + 12] == expected
    assert (gate is None) == (delay is None)
    blind = delay in (1, 7, 13)
    target = (
        delay == 7
        if blind
        else ((p == (34,) and delay == 0) or (p != (34,) and delay == 6))
    )
    s = signs(pages, 18)
    z = signs(pages, 31)
    if delay is not None:
        t = first if blind else next(t for t, n in pulses(reports) if t >= first)
        assert reports == reference[: len(reports)]
        if not blind:
            assert t == expected[0][0]
        assert reports[-1][0] == t + delay and reports[-1][2] == (3 if target else 1)
        assert all(row[0] < t + delay for row in reports[:-1])
        cut = gate[18] - start[18]
        assert s.index("+", cut) - cut == (3 if target else 2)
        old = signs(baseline[4], 31)
        before, change = {1: (182, 192), 7: (192, 202), 13: (200, 210)}[
            t + delay - first
        ]
        assert gate[31] - start[31] == before + 18 * k
        assert (
            next(i for i, (a, b) in enumerate(zip(old, z), 1) if a != b)
            == change + 18 * k
        )
        if target:
            assert D[31][2] == 18 and bytes.fromhex(pages["31"])[191 + 18 * k] == 250
    assert (s[267 + 24 * k] == "+") == target
    pair = z[191 + 18 * k] + z[201 + 18 * k]
    assert pair == (
        "--" if target else "+-" if delay == 1 or (p != (34,) and delay == 0) else "-+"
    )
    full = z + signs(finish, 31)
    index = [i + 1 for i in range(len(full)) if full.startswith(ALARM, i)]
    assert index == ([198 + 18 * k] if target else [])
    return target, full


def check():
    totals = Counter()
    bags = {}
    extra = []
    controls = {}
    before = {}
    raw = decompress((HERE / "blind.json.gz").read_bytes())
    assert (
        sha256(raw).hexdigest()
        == "f957b3f9bb056bbc637e4c85104f65b3f1229888d222391f9aea5f1a785d0c75"
    )
    blindrows = json.loads(raw)
    for reverse, (flip, cold, rows) in zip((False, True), archive(), strict=True):
        assert reverse == flip
        slots, h0, l0 = X["initial"](1744, flip, cold)
        jobs = product(PREPS, BUDGETS, [(0, None), *product(WINDOWS, (0, 6))])
        originals = {}
        bflip, bcold, tests = blindrows[int(flip)]
        assert (bflip, bcold) == (flip, cold)
        jobs = list(jobs) + list(product(PREPS, BUDGETS, product(WINDOWS, (1, 7, 13))))
        rows = rows + tests
        for (params, data), (p, budget, (k, d)) in zip(rows, jobs, strict=True):
            assert params == [list(p), *budget, k, d]
            h, lane = h0, l0
            for u, book in zip(p, data[0], strict=True):
                h, lane, w = X["replay"](h, slots, [u], lane)
                assert book == w
            assert R["price"](h) == len(p)
            start = [
                sum(len(a.get(str(v), "")) // 2 for a in [cold] + data[0]) for v in V
            ]
            counts = replay(h, slots, lane, *budget, start, data)
            assert bags.setdefault((flip, budget), counts) == counts
            if d is None:
                originals[p, budget] = data
                for v, n in ((18, 24), (31, 18)):
                    word = bytes.fromhex(data[4][str(v)])
                    for j in WINDOWS:
                        part = word[(10 + j) * n : (11 + j) * n]
                        assert before.setdefault((flip, v), part) == part
            baseline = originals[p, budget]
            for j in WINDOWS if d is None else [k]:
                answer, s = check_trial(p, j, d, data, baseline, start)
            if d in (1, 7, 13):
                key = (flip, p, budget, k, d)
                if key in controls:
                    assert controls[key] == data
                continue
            if d is not None:
                offset = d + (7 if p == (34,) else 1)
                controls[flip, p, budget, k, offset] = data
            extra.append((answer, s))
            totals[d, answer] += 1
    assert totals == {
        (None, False): 24,
        (0, True): 18,
        (0, False): 54,
        (6, True): 54,
        (6, False): 18,
    }
    assert len(controls) == 144 and len(blindrows) == 2
    print("Delay and joint response", dict(totals), "plus 216 covered controls")
    old = [signs(b[2], 31) for _, _, panel in R["archive"]() for _, b, _ in panel]
    assert len(old) == 258 and sum(ALARM in z for z in old) == 10
    long = ALARM + "--+-+-+-"
    assert len(long) == 25 and all(long not in z for z in old)
    assert all((long in z) == a for a, z in extra)
    print(
        "17-sign alarm gave ten false hits in 258 older releases. 25 signs gave none."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
