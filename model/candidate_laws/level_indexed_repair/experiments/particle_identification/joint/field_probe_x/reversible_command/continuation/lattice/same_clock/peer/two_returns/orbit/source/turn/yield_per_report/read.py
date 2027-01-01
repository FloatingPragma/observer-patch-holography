"""Gross grants saved per report on closed branch turns."""

from collections import Counter
from fractions import Fraction as Q
from itertools import groupby
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
TURN = run_path(str(HERE.parent / "read.py"))
ARCHIVE = TURN["SOURCE"]["archive"]
DIGEST = "2612dd6a7d61d33efa992412ea0626aab3fdf80b794d10218c5f61f0d7b71dd0"


def groups(word, n):
    rows = word.split(bytes(range(3)))
    assert not rows[0] and len(rows) > n + 1
    assert all(all(c >= 3 for c in g) for g in rows[1 : n + 1])
    return rows[1 : n + 1]


def reports(run, chart, p, h, tag, start, end):
    """Use each registered H book alone. Check the first and last report numbers."""
    payer = 3 + chart[h][1].index(p)
    _, back = run["marks"][tag]
    word = bytes.fromhex(run["record"]["words"][str(h)])
    q = 0
    last = 0
    seen = []
    for op, m in zip((c for c in word if c >= 3), back, strict=True):
        q += int(op == payer)
        if q > end:
            break
        if m > last and q > start:
            assert m - last == 3 and op == payer
            seen.append(m)
        last = m
    assert q > end and len(seen) == sum(
        start < j <= end for j in TURN["reports"](run, chart, p, h, tag)
    )
    return len(seen)


def closed(books, chart, mid, leaf, n0, n1, reports, slow):
    """Check the actual branch turnover and the pending leaf at both cuts."""
    blocks = [
        (issued, list(batch))
        for issued, batch in groupby(books[mid], lambda op: op < 3)
    ]
    assert all(issued == bool(i % 2) for i, (issued, _) in enumerate(blocks[: 2 * n1]))

    def outgoing(j):
        return [chart[mid][0][c] for c in blocks[2 * j - 1][1]]

    assert (leaf in outgoing(n0)) == (leaf in outgoing(n1))
    issued = Counter(u for j in range(n0 + 1, n1 + 1) for u in outgoing(j))
    receipts = Counter(
        chart[mid][1][c - 3] for j in range(n0, n1) for c in blocks[2 * j][1]
    )
    assert issued.total() == receipts.total() == 9 * reports
    assert issued[leaf] == 3 * reports and receipts[leaf] == reports
    assert issued[-1] == (3 if slow else 0) * reports
    assert sorted(chart[leaf][0]) == [-1, -1, mid] and chart[leaf][1].count(mid) == 1
    # Once the initial grant has cleared, each incoming unit pays next time.
    # A leaf gets at most one unit per group. Its last pending bit repeats.
    leaf_ops = [op for op in books[leaf] if op < 3]
    count = sum(leaf in outgoing(j) for j in range(1, n0 + 1))
    count += sum(c < 3 for c in books[leaf]) - sum(c >= 3 for c in books[leaf])
    start = count - int(leaf in outgoing(n0))
    paid = Counter(chart[leaf][0][c] for c in leaf_ops[start : start + 3 * reports])
    assert paid == Counter({mid: reports, -1: 2 * reports})


def audit(lab, control, reference, stats):
    p, h, d, s, x, f, y = lab["sites"]
    assert control["sites"] == lab["sites"] == reference["sites"]
    chart = {int(u): row for u, row in lab["chart"].items()}
    assert chart[d] == reference["chart"][str(d)]
    door = 3 + chart[d][1].index(f)

    def external(rows):
        return tuple(bytes(c for c in row if c != door) for row in rows)

    old = external(
        groups(bytes.fromhex(reference["runs"]["free"]["words"][str(d)]), 128)
    )
    assert sum(map(len, old[24:128])) == 132
    assert sum(map(len, old[32:128])) == {662994: 122, 1728332: 123}[p]
    assert set(control["bills"]) == {k for k in lab["runs"] if k.endswith("0")}
    results = {}
    for key, run in lab["runs"].items():
        active = key.endswith("1")
        count, _, _ = TURN["R"]["replay"](lab, chart, key)
        stats["payments"] += count
        books = {int(u): bytes.fromhex(v) for u, v in run["record"]["words"].items()}
        dp = groups(books[d], 128)
        pp = groups(books[p], 128 + 8 * active)
        assert external(dp) == old
        bills = run["bills"] if active else control["bills"][key]
        if not active:
            assert set(bills) == {"24", "32", "128"}
            for label, bill in bills.items():
                t = int(label)
                # Neither buyer receives a grant. The cut follows t full triples.
                bank = {
                    u: 321 - 3 * t + sum(map(len, book[:t]))
                    for u, book in ((p, pp), (d, dp))
                }
                TURN["EARLY"]["purchase"](chart, Counter(bank), Counter(), (p, d), bill)
                stats["passive bills"] += 1

        def increases(first, last):
            def price(j, t):
                return bills[str(t)]["requests"][j].count("1")

            return tuple(price(j, last) - price(j, first) for j in (0, 1))

        for a, b in ((24, 32), (32, 128), (24, 128), (32, 127)):
            if not active and b == 127:
                continue
            extra = 8 if active and b > 32 else 0
            n = b - a
            m = n + extra
            bp, bd = increases(a, b)
            exterior = sum(map(len, old[a:b]))
            fast = 3 * n - exterior - bd
            slow = 3 * m - n - bp - fast
            # Keep the actual buyer arrivals out of the estimate.
            actual = Counter(
                chart[p][1][c - 3] for row in pp[a : b + extra] for c in row
            )
            assert actual[h] == n and sum(row.count(door) for row in dp[a:b]) == fast
            if b == 127:
                assert slow + fast == actual[s] + actual[f]
                stats["edge", fast - actual[f]] += 1
                continue
            assert (slow, fast) == (actual[s], actual[f])
            nx, ny = (reports(run, chart, p, h, tag, a, b + extra) for tag in "XY")
            closed(books, chart, s, x, a, b, nx, True)
            closed(books, chart, f, y, a, b, ny, False)
            assert (8 * nx, 8 * ny) == (m, m + n)
            assert (Q(slow, nx), Q(2 * fast, ny)) == (3, 6)
            # One conversion shared between both outputs would require equality.
            residual = Q(2 * fast, slow) / Q(ny, nx) ** 2
            assert residual == 2 * Q(nx, ny)
            if not extra:
                assert residual == 1
            results[key, a, b] = (
                3 * m,
                3 * n,
                nx,
                ny,
                slow,
                2 * fast,
                bp,
                bd,
                residual,
            )

    def span(name, active, start):
        return results[name + str(active), start, 128]

    for name in sorted(k[:2] for k in lab["runs"] if k.endswith("0")):
        long = span(name, 0, 24)
        short = span(name, 0, 32)
        driven = span(name, 1, 32)
        assert long == (312, 312, 13, 26, 39, 156, 91, 102, 1)
        assert short[:7] == (288, 288, 12, 24, 36, 144, 84)
        assert driven[:7] == (312, 288, 13, 25, 39, 150, 102)
        assert driven[7] == {662994: 91, 1728332: 90}[p]
        assert driven[-1] == Q(26, 25)
        assert span(name, 1, 24)[-1] == Q(28, 27)
        # Different actual copies, paired by the same fast opening.
        partner = name[0] + ("X" if name[1] == "S" else "S")
        if name[1] == "S":
            for left, right, expected in (
                (long, span(partner, 0, 32), (25, 50)),
                (driven, span(partner, 1, 32), (26, 50)),
            ):
                assert sum(left[:2]) + sum(right[:2]) == 1200
                assert tuple(left[i] + right[i] for i in (2, 3)) == expected
            stats["pooled"] += 1
        stats["matched"] += 1


def check():
    runs = ARCHIVE(HERE.parent / "books.json.gz", TURN["DIGEST"])
    prior = ARCHIVE(HERE.parents[3] / "books.json.gz", TURN["EARLY"]["DIGEST"])
    controls = ARCHIVE(HERE / "passive.json.gz", DIGEST)
    stats = Counter()
    for lab, control, reference in zip(runs, controls, prior, strict=True):
        audit(lab, control, reference, stats)
    assert [stats["edge", j] for j in (-1, 0, 1)] == [4, 8, 4]
    return tuple(stats[k] for k in ("payments", "passive bills", "matched", "pooled"))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print(check())
