"""Compare P's receipts, the buyers' work and H's registered Y replies."""

from gzip import decompress
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
VERIFY = run_path(str(HERE / "verify.py"))
WHEEL = run_path(str(HERE.parents[3] / "wheel.py"))
DIGEST = "7f4449f8b465dfc6f30fea5cbee528ccea024032a1416949336caa63c21915d1"


def clock(chart, sites, run):
    """Read H's Y marks at each P receipt and date the originating H credit."""
    p, h, _, _, _, _, _ = sites
    mark = 3 + chart[h][1].index(p)
    payments = (v for v in bytes.fromhex(run["words"][str(h)]) if v >= 3)
    q = previous = 0
    timeline = [0]
    dates = [0]
    for op, value in zip(payments, run["marks"][1], strict=True):
        if op == mark:
            q += 1
            timeline.append(value)
        elif q <= 81:
            assert value == previous
        dates.append(q)
        previous = value
    return timeline, [0] + [dates[m] for m in run["marks"][0]]


def predicted(chart, sites, g, early, n):
    """Use only two sets of doors, scheduled inputs and the registered route."""
    p, _, _, _, _, f, y = sites
    steady, step = WHEEL["cycle"](chart, p, f, y, 2)
    state = (0, 0, 0, 0)
    reports = [0]
    leaf_count = middle = hub = 0
    bits = []
    for t in range(1, 81):
        reports.append(hub)
        state, (paid, back, out) = step(state)
        if back:
            middle = leaf_count
        if paid:
            hub = middle
        bits.append(int(paid))
        leaf_count += int(y in out)
        if t in range(64, 81):
            assert state == steady[(2 * t + g + 3 * early + n) % 8]
        if t == 8:
            state = (state[0] + g, *state[1:])
        if t == 48 and early:
            state = (state[0], state[1] + 1, *state[2:])
        if t == 49:
            state = (state[0] + n, *state[1:])
            if n == 2:
                reports.append(hub)
    return bits, reports


def bill(run, cut):
    return tuple(s.count("1") for s in run["bills"][str(cut)]["requests"])


def audit(lab):
    p, h, d, s, x, f, y = sites = lab["sites"]
    chart = {int(u): row for u, row in lab["chart"].items()}
    panel = (1, 3) if p == 662994 else (3, 5)
    assert chart[p][0][0] == f and sorted(chart[f][1]) == sorted((p, d, y))
    assert sorted(chart[y][1]) == [-1, -1, f]
    runs = {tuple(map(int, k)): v for k, v in lab["runs"].items()}
    assert set(runs) == set(product(range(8), range(2), range(3)))
    data = {}
    total = returned = 0
    for args, run in runs.items():
        g, early, n = args
        count, facts, b = VERIFY["replay"](lab, chart, f"{g}{early}{n}")
        total += count
        marks, dates = clock(chart, sites, run)
        bits, reports = predicted(chart, sites, *args)
        assert bits == b and reports == marks[: len(reports)], args
        # H alone can already tell by 53 without g, the doors or P's command.
        assert (marks[48] - marks[53]) % 3 == early
        replies = [
            q for q in range(len(reports) - 16, len(reports)) if marks[q] > marks[q - 1]
        ]
        assert len(replies) == 4 and all(q - dates[marks[q]] == 3 for q in replies)
        returned += len(replies)
        data[args] = facts, b, reports

    for g in range(8):
        for n in range(3):
            late, early = (runs[g, i, n] for i in range(2))
            (past, a, ah), (other, b, bh) = (data[g, i, n] for i in range(2))
            assert past[48] == other[48]
            assert past[49] == data[g, 0, 0][0][49]
            assert other[49] == data[g, 1, 0][0][49]
            assert sum(a[64:68]) == sum(b[64:68]) == 3
            assert (a[64:68] == b[64:68]) == bool((g + n) % 2)
            for t in (49, 54, 55, 68):
                assert bill(early, t)[0] - bill(late, t)[0] == sum(a[:t]) - sum(b[:t])
            if g % 2 and not n:
                assert past[80] == other[80]
                assert all(
                    bill(early, t)[0] == bill(late, t)[0] for t in (49, 54, 55, 68)
                )
            if g not in panel:
                continue
            words0, y0, *reports0 = past[49]
            words1, y1, *reports1 = other[49]
            assert words0 == words1 and reports0 == reports1
            assert bill(late, 49) == bill(early, 49)
            assert len(y1) == len(y0) + 1
            assert sum(chart[y][0][j] < 0 for j in y1 if j < 3) == 1 + sum(
                chart[y][0][j] < 0 for j in y0 if j < 3
            )
            i = panel.index(g)
            first = next(q for q in range(len(ah)) if ah[q] != bh[q])
            assert first == 52 - i + int(n == 2)
            if not n:
                assert a[48:50] == b[48:50] == [1 - i, i]
            if n == 1:
                t = 55 - i
                assert [q for q in range(53, 57) if not a[q - 1]] == [t]
                assert [q for q in range(53, 57) if not b[q - 1]] == [t + 1]
                assert bill(early, t)[0] == bill(late, t)[0] - 1
                assert (a[48], a[54], b[48], b[54]) == (1 - i, i, 1 - i, 1 - i)
            print(
                p,
                g,
                n,
                "".join(map(str, a[48:56])),
                "".join(map(str, b[48:56])),
                "H first",
                first,
                "bills",
                [bill(row, 55 - i) for row in (late, early)],
            )
    print(p, total, returned)
    return total


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    raw = decompress((HERE / "books.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == DIGEST
    labs = json.loads(raw)
    assert [a["sites"][0] for a in labs] == [662994, 1728332]
    print("Matched non-sink payments", sum(map(audit, labs)))
