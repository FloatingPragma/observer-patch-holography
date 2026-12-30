"""Check weighted receipt clocks against the payers and receipts on each book."""

from fractions import Fraction as Q
from math import lcm
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
C = run_path(str(HERE.parent / "clock_read.py"))["G"]
LOG, PAIRS = C["signed"](C["load"](HERE.parent / "feedback/period.json.gz"), False)


def certificates(weight, *, books=None, frozen=None):
    a, b = weight.numerator, weight.denominator
    totals = {
        u: sum(b if side == "in" else a for side, _, _ in word)
        for u, word in LOG.items()
    }
    # All dates integral in this unit.  One 1950 pilot gap has SCALE units.
    scale = lcm(*totals.values()) * 5000
    logs, pairs = C["signed"](books, False) if books is not None else (LOG, PAIRS)
    dates = {}
    for u, words in logs.items():
        if u not in LOG:
            assert u in (1947, 1949) and all(side == "in" for side, _, _ in words)
            continue
        rate = 2 * scale // totals[u]
        assert rate * totals[u] == 2 * scale
        last_in = max(j for j, e in enumerate(LOG[u]) if e[0] == "in")
        issues = len(LOG[u]) - last_in - 1
        last = -issues * a * rate
        t = 0
        row = []
        for side, _, _ in words:
            if side == "in":
                t += b * rate
                last = t
                issues = 0
                row.append(last)
            else:
                t += a * rate
                issues += 1
                row.append(last + issues)
        assert all(y > x for x, y in zip(row, row[1:]))
        if books is None:
            assert row[-1] < row[0] + 2 * scale
        dates[u] = row

    # Only the largest lower bound for each ordered pair of origins matters.
    edges = {}
    for (v, j), (u, i) in pairs.items():
        if v not in LOG:
            continue
        q = dates[u][i] - dates[v][j] + 1
        if (u, v) not in edges or q > edges[u, v]:
            edges[u, v] = q

    def verify(off):
        # Every sink receipt can be placed strictly after both its payer
        # issue and its preceding receipt. These sinks send nothing here.
        last_sink = {}
        flights = []
        for (v, j), (u, i) in pairs.items():
            depart = off[u] + dates[u][i]
            if v in off:
                arrive = off[v] + dates[v][j]
            else:
                # The archive reader enumerates each local book in order.
                old_index, old_date = last_sink.get(v, (-1, depart))
                assert j == old_index + 1
                arrive = max(old_date, depart) + 1
                last_sink[v] = (j, arrive)
            flights.append(arrive - depart)
        assert min(flights) > 0
        return len(flights), Q(min(flights), scale), Q(max(flights), scale)

    if frozen is not None:
        assert all(frozen[v] >= frozen[u] + q for (u, v), q in edges.items())
        return verify(frozen)
    off = dict.fromkeys(LOG, 0)
    for _ in off:
        changed_offset = False
        for (u, v), q in edges.items():
            if off[v] < off[u] + q:
                off[v] = off[u] + q
                changed_offset = True
        if not changed_offset:
            verify(off)
            return off
    raise ValueError("No positive assignment of these issue and receipt dates.")


def changed(raw, mark):
    archive = C["load"](HERE.parent / "feedback/marks.json.gz")[mark]
    parsed = run_path(str(HERE.parent / "feedback/paired.py"))["local"]
    out = dict(raw)
    for u, peer, offset in ((1945, 1950, 2), (1950, -1945, 1)):
        events = parsed(archive, u)
        dates = [j for j, v in enumerate(events) if v == peer]
        a, b = dates[398] + offset, dates[698] + offset
        out[str(u)] = bytes.fromhex(archive[str(u)])[a:b].hex()
    n = len(mark.split("/"))
    for u in (1947, 1949):
        vals = bytes.fromhex(archive[str(u)])[-n:]
        assert parsed({str(u): vals.hex()}, u) == [-1950] * n
        out[str(u)] = vals.hex()
    return out


if __name__ == "__main__":
    raw = C["load"](HERE / "held.json.gz")
    assert changed(raw, "437/637") == raw
    if not __debug__:
        raise SystemExit("Enable assertions.")
    fixed = certificates(Q(1, 2), books=raw)
    assert len(fixed) == len(LOG) == 752
    for row in [None, "437/637", "400", "401", "437"]:
        x = certificates(
            Q(1, 2), books=changed(raw, row) if row else None, frozen=fixed
        )
        expected = 1140 if row is None else 171006 if row == "437/637" else 171003
        assert x[0] == expected and x[1] == Q(1, 12600000)
        print(
            row or "Original block",
            "matched transfers, shortest and longest assigned transit",
            x,
            flush=True,
        )
