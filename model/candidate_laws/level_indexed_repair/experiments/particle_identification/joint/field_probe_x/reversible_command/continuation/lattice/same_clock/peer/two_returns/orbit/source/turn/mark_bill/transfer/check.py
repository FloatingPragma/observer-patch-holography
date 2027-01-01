"""Test a frozen Y-mark price prediction on new drives and report the transients."""

from collections import Counter
from itertools import groupby
from pathlib import Path
from runpy import run_path

TURN = Path(__file__).resolve().parents[2]
READER = run_path(str(TURN / "yield_per_report/read.py"))
SOURCE = READER["TURN"]
ARCHIVE = READER["ARCHIVE"]
EARLY = SOURCE["EARLY"]
ISSUES = bytes(range(3))


def intakes(words, u):
    rows = bytes.fromhex(words[str(u)]).split(ISSUES)
    assert rows[0] == b""
    return rows[1:]


def clock(run, chart, p, h, f, stats):
    """P aligns its issue blocks with H's P receipts, including the extra blocks."""
    words = run["record"]["words"]
    turns = intakes(words, p)
    ops = bytes.fromhex(words[str(h)])
    readings, reports = {}, {}
    arrived = {}
    extra = []
    q = ordinal = last = 0
    previous = None
    out, back = run["marks"]["Y"]
    counts = [0]
    for op, m in zip((c for c in ops if c >= 3), back, strict=True):
        payer = op == 3 + chart[h][1].index(p)
        counts.append(ordinal + payer)
        if not payer:
            assert m == last
            continue
        row = turns[ordinal]
        ordinal += 1
        if row:
            assert 3 + chart[p][1].index(h) in row
            q += 1
            arrived[q] = 3 + chart[p][1].index(f) in row
        else:
            extra.append(q)
        if m > last:
            if ordinal > 32:
                reports[ordinal] = m, ordinal - counts[out[m - 1]]
            if q >= 20:
                if not row:
                    stats["extra reports"] += 1
                if previous is not None:
                    stats["gap", q - previous] += 1
                stats["round trip", ordinal - counts[out[m - 1]]] += 1
                previous = q
            t, last = q, m
        if row and q >= 24:
            readings[q] = t, m, int(arrived[t - 2])
        if q == 128:
            break
    assert q == 128
    return readings, extra, reports


def correction(p, k, b):
    if k not in range(4):
        return None
    assert p in (662994, 1728332)
    return ((1, 2, 3 - b, 4 - b) if p == 662994 else (2, 2 + b, 3, 4))[k]


def forecast(p, t, m, b, extra, omit=False, start=32):
    # Slots Y, D and P, numbered according to the cyclic door order at F.
    y = 0 if p == 662994 else 1
    d = 1 - y
    hand = (1 - y) if b else 2
    count = m - b if y == 0 else m
    carry = 0
    pending = True
    arrivals = m
    deposits, reports, paid_p = {}, {}, {}
    for j in range(t - 1, 129):
        income = 2 + pending + (not omit and j - 1 in extra)
        issues = min(3, income + carry)
        carry += income - issues
        slots = {(hand + i) % 3 for i in range(issues)}
        hand = (hand + issues) % 3
        if pending and j < 128:
            assert 2 in slots
            date = j + 1 + sum(u < j for u in extra)
            if date > start:
                reports[date] = arrivals, 3 + sum(j - 2 <= u < j for u in extra)
        count += d in slots
        paid_p[j] = int(2 in slots)
        deposits[j] = count
        arrivals += y in slots
        pending = y in slots and (arrivals - m) % 3 == 0
    return deposits, reports, paid_p


def check_start(words, chart, sites, key, start):
    """Check, outside the decoder, what the start means on the actual branch."""
    p, _, d, _, _, f, y = sites
    t, m, b = start
    assert 21 <= t <= 24 or 29 <= t <= 32
    turns = [
        tuple(batch)
        for send, batch in groupby(bytes.fromhex(words[str(f)]), lambda c: c < 3)
        if send
    ][: t - 2]
    iy = chart[f][0].index(y)
    assert chart[f][0] == ([y, d, p] if p == 662994 else [d, y, p])
    assert len(turns[-1]) == 2 and iy in turns[-1] and (2 in turns[-1]) == b
    assert sum(iy in row for row in turns) == m
    # No stored excess at F after the issues. Y has one pending receipt.
    gf, gy = {"F": (2, 0), "V": (1, 2), "Y": (0, 2), "W": (0, 1)}[key[0]]
    y_ops = [op for op in bytes.fromhex(words[str(y)]) if op < 3]
    assert chart[y][0][y_ops[m - 1 + gy]] == f
    replies = y_ops[: m - 1 + gy].count(chart[y][0].index(f))
    assert sum(map(len, turns)) == 2 * (t - 2) + gf + replies


def audit(lab, control, reference, stats):
    p, h, d, _, _, f, _ = lab["sites"]
    assert lab["sites"] == reference["sites"] == control["sites"]
    chart = {int(u): row for u, row in lab["chart"].items()}
    assert chart[d] == reference["chart"][str(d)]
    door = 3 + chart[d][1].index(f)

    def exterior(rows):
        return [bytes(c for c in row if c != door) for row in rows[:128]]

    old = exterior(intakes(reference["runs"]["free"]["words"], d))
    for key, run in lab["runs"].items():
        active = key.endswith("1")
        words = run["record"]["words"]
        readings, extra, reports = clock(run, chart, p, h, f, stats)
        schedule = list(range(32, 117, 12)) if active else []
        assert extra == schedule
        start = readings[32]
        predicted, replies, _ = forecast(p, *start, schedule)
        omitted, _, _ = forecast(p, *start, schedule, omit=True)
        assert replies == reports
        check_start(words, chart, lab["sites"], key, start)
        for _, duration in replies.values():
            stats["forecast echo", duration] += 1
        bills = run["bills"] if active else control["bills"][key]
        dr = intakes(words, d)
        assert exterior(dr) == old
        for q, (t, m, b) in readings.items():
            offset = 0 if q <= 32 else (q - 33) % 12 + 1
            k = q - t
            c = correction(p, k, b)
            actual = sum(row.count(door) for row in dr[:q])
            residual = None if c is None else actual - m - c
            if q > 32:
                assert predicted[q] == actual
                stats["deposits"] += 1
                stats["omit command failures"] += omitted[q] != actual
            if active and 1 <= offset <= 7:
                stats["transient failures", offset] += residual != 0
                stats["out of range"] += residual is None
            if offset == 0 or offset >= 8:
                assert residual == 0
                stats["stable"] += 1
                if correction(p, k, 0) != c:
                    stats["zero bit failures", active] += 1
            if str(q) in bills:
                bill = bills[str(q)]
                price = bill["requests"][1].count("1")
                exterior_count = sum(map(len, old[:q]))
                assert price == 40 + 3 * q - exterior_count - actual
                if offset == 0 or offset >= 8:
                    stats["stable bills"] += 1
                if q > 32:
                    assert price == 40 + 3 * q - exterior_count - predicted[q]
                    stats["forecast bills", active] += 1
                    stats["omit bill failures"] += omitted[q] != predicted[q]
                if not active:
                    bank = Counter(
                        {
                            u: 321 - 3 * q + sum(map(len, intakes(words, u)[:q]))
                            for u in (p, d)
                        }
                    )
                    EARLY["purchase"](chart, bank, Counter(), (p, d), bill)
        stats["payments"] += SOURCE["R"]["replay"](lab, chart, key)[0]


def check():
    trials = ARCHIVE(TURN / "books.json.gz", SOURCE["DIGEST"])
    controls = ARCHIVE(TURN / "yield_per_report/passive.json.gz", READER["DIGEST"])
    references = ARCHIVE(TURN.parents[2] / "books.json.gz", EARLY["DIGEST"])
    stats = Counter()
    for lab, control, reference in zip(trials, controls, references, strict=True):
        audit(lab, control, reference, stats)
    assert stats["payments"] == 618808
    assert (stats["stable"], stats["stable bills"]) == (1568, 832)
    assert sum(stats["zero bit failures", a] for a in (False, True)) == 284
    assert [stats["transient failures", j] for j in range(1, 8)] == [
        48,
        48,
        40,
        40,
        32,
        8,
        0,
    ]
    assert stats["extra reports"] == 32 and stats["out of range"] == 16
    assert [stats["gap", k] for k in (3, 4, 5)] == [80, 764, 16]
    assert stats["deposits"] == 3072 and stats["omit command failures"] == 1360
    assert [stats["forecast bills", a] for a in (False, True)] == [16, 1152]
    assert stats["omit bill failures"] == 1024
    assert [stats["forecast echo", k] for k in (3, 4)] == [704, 80]
    return stats


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print(check())
