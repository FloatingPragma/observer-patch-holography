"""Continue two measured branches from reported dates and one earlier bit at P."""

from collections import Counter
from itertools import groupby
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE / "check.py"))
TURN = R["SOURCE"]
EXTRA = tuple(range(32, 117, 12))


def trace(run, chart, p, h, tag, end):
    text = bytes.fromhex(run["record"]["words"][str(h)])
    out, back = run["marks"][tag]
    index = old = 0
    counts = [0]
    reports = {}
    for op, m in zip((c for c in text if c >= 3), back, strict=True):
        payer = op == 3 + chart[h][1].index(p)
        if index == end:
            break
        index += payer
        counts.append(index)
        if m > old:
            assert payer
            reports[index] = (m, index - counts[out[m - 1]])
            old = m
    assert index == end
    return reports


def advance(doors, p, leaf, t, m, bit, extra, omit=False):
    """At t-2 the leaf has just received m. Track the previous H contact it heard."""
    n = sum(u >= 0 and u != leaf for u in doors)
    assert n in (1, 2) and p in doors
    # The last two fast issues include the leaf. Slow sent only to the leaf.
    slot = doors.index(leaf)
    if n == 2 and ((doors[(slot - 1) % 3] == p) != bit):
        slot = (slot + 1) % 3
    hand = (slot + 1) % 3
    current = m
    pending = True
    carry = 0
    unreported = None
    previous = t - 3
    paid = {}
    reports = {}

    def prior(i):
        return i + sum(u < i for u in extra)

    for i in range(t - 1, 129):
        # The leaf returns on the ordinary intake after each third receipt.
        if pending:
            unreported = (current, previous)
        income = n + int(pending) + int(not omit and i - 1 in extra)
        take = min(3, income + carry)
        carry += income - take
        payments = tuple(doors[(hand + k) % 3] for k in range(take))
        hand = (hand + take) % 3
        paid[i] = int(p in payments)
        if paid[i] and unreported:
            mark, sent = unreported
            received = prior(i) + 1
            if 32 < received <= prior(128):
                reports[received] = (mark, received - sent)
            unreported = None
        if leaf in payments:
            current += 1
            previous = prior(i - 1)
        pending = leaf in payments and (current - m) % 3 == 0
    return paid, reports


def check():
    trials = R["ARCHIVE"](R["TURN"] / "books.json.gz", TURN["DIGEST"])
    copies = R["ARCHIVE"](
        R["TURN"] / "yield_per_report/passive.json.gz", R["READER"]["DIGEST"]
    )
    free = R["ARCHIVE"](R["TURN"].parents[2] / "books.json.gz", R["EARLY"]["DIGEST"])
    stats = Counter()
    for lab, control, ref in zip(trials, copies, free, strict=True):
        p, h, d, s, x, f, y = lab["sites"]
        chart = {int(k): v for k, v in lab["chart"].items()}
        exterior = R["intakes"](ref["runs"]["free"]["words"], d)
        fd = 3 + chart[d][1].index(f)
        for key, run in lab["runs"].items():
            active = key.endswith("1")
            extra = EXTRA if active else ()
            words = run["record"]["words"]
            slow = trace(run, chart, p, h, "X", 32)
            fast = trace(run, chart, p, h, "Y", 32)
            tx = max(slow)
            mx = slow[tx][0]
            ty = max(fast)
            my = fast[ty][0]
            early = R["intakes"](words, p)[:32]
            b = int(3 + chart[p][1].index(f) in early[ty - 3])
            nx, rx = advance(chart[s][0], p, x, tx, mx, None, extra)
            ny, ry = advance(chart[f][0], p, y, ty, my, b, extra)
            wrong, rw = advance(chart[s][0], p, x, tx, mx, None, extra, omit=True)
            dep, old, fp = R["forecast"](p, ty, my, b, extra)
            assert ry == old and ny == fp
            last = 128 + len(extra)
            for tag, got in (("X", rx), ("Y", ry)):
                actual = trace(run, chart, p, h, tag, last)
                target = {t: z for t, z in actual.items() if 32 < t <= last}
                assert got == target, (
                    p,
                    key,
                    tag,
                    list(got.items())[:5],
                    list(target.items())[:5],
                )
                stats[tag] += len(got)
                assert len(got) == (12 if tag == "X" else 24) + int(active)
                stats[tag, "active" if active else "passive"] += len(got)
                for _, gap in got.values():
                    stats[tag, gap] += 1
            stats["wrong X tables"] += rx != rw
            issues = [
                tuple(group)
                for send, group in groupby(
                    bytes.fromhex(words[str(s)]), lambda c: c < 3
                )
                if send
            ]
            assert issues[tx - 3] == (chart[s][0].index(x),)
            assert sum(chart[s][0].index(x) in row for row in issues[: tx - 2]) == mx
            xops = [op for op in bytes.fromhex(words[str(x)]) if op < 3]
            # Only the verification sees the grant to X and its private book.
            assert chart[x][0][xops[mx - 1 + int(key[1] == "X")]] == s
            observed, _ = TURN["at_p"](
                bytes.fromhex(words[str(p)]), chart[p][1], h, s, f, active
            )
            income = wrong_income = sum(map(len, early))
            bills = run["bills"] if active else control["bills"][key]
            for i in range(33, 129):
                assert (nx[i], ny[i]) == observed[i - 1]
                stats["intake pairs"] += 1
                stats["wrong intake"] += wrong[i] != nx[i]
                income += 1 + nx[i] + ny[i]
                wrong_income += 1 + wrong[i] + ny[i]
                if str(i) in bills:
                    bp, bd = [w.count("1") for w in bills[str(i)]["requests"]]
                    assert bp == 40 + 3 * (i + sum(j < i for j in extra)) - income
                    stats["wrong P bills"] += income != wrong_income
                    baseline = sum(len(row) - row.count(fd) for row in exterior[:i])
                    assert bd == 40 + 3 * i - baseline - dep[i]
                    stats["bill pairs"] += 1
    assert (stats["intake pairs"], stats["bill pairs"]) == (3072, 1168)
    assert (stats["wrong intake"], stats["wrong X tables"]) == (760, 16)
    assert stats["wrong P bills"] == 1024
    assert [stats["X", n] for n in (3, 4, 5)] == [352, 40, 8]
    assert [stats["Y", n] for n in (3, 4)] == [704, 80]
    return stats


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    print(check())
