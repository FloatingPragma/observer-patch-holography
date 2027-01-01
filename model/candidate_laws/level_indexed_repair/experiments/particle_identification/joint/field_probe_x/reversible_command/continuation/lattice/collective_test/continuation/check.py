"""Joined past at P and D, read from existing books. No service dates."""

from collections import Counter
from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

READER = run_path(str(Path(__file__).resolve().parents[1] / "check.py"))
# Earlier or later positions and the cost in complete turns at F.
OFFSET = {
    "free": (0, 0),
    "home": (0, 0),
    "one": (1, 0),
    "two": (2, 0),
    "three": (3, 0),
    "four": (4, 0),
    "leaf": (3, -2),
}
WINDOW = range(40, 80)


def report(chart, books, p, d, f):
    """Cumulative F numbers at P and D, independently at F on its P count."""
    anchors = {}
    counts = {}
    for i in (p, d):
        code = 3 + chart[i][1].index(f)
        groups = books[i].split(bytes(range(3)))
        assert not groups[0] and len(groups) > 80
        n = 0
        for q in range(1, 80):
            assert all(c >= 3 for c in groups[q])
            n += 3 + len(groups[q])
            anchors[i, q] = n
            counts[i, q] = books[i][:n].count(code)

    groups = books[f].split(bytes([3 + chart[f][1].index(p)]))
    assert len(groups) > 81
    for i in (p, d):
        code = chart[f][0].index(i)
        total = 0
        for q in range(80):
            total += groups[q].count(code)
            if q >= 16:
                assert total == counts[i, q]
    return anchors, {q: (counts[p, q], counts[d, q]) for q in range(16, 80)}


def cuts(chart, books, anchors, p, d, f, y, counts):
    """Recover all outgoing counts and compare the two F tickets at each cut."""
    tickets = READER["tickets"](chart, books)
    end, issued, received = Counter(), Counter(), Counter()
    exterior = []
    for q in WINDOW:
        todo = [(i, anchors[i, q]) for i in (p, d)]
        while todo:
            i, n = todo.pop()
            if n <= end[i]:
                continue
            for code in books[i][end[i] : n]:
                if code < 3:
                    assert code == issued[i] % 3
                    issued[i] += 1
                else:
                    j = chart[i][1][code - 3]
                    todo.append((j, tickets[j, i][received[j, i]]))
                    received[j, i] += 1
            end[i] = n
        assert all(end[i] == anchors[i, q] for i in (p, d))
        # Independent comparison with the issues at the pooled cut.
        pair = tuple((issued[f] + 2 - chart[f][0].index(i)) // 3 for i in (p, d))
        assert pair == counts[q] and pair[1] - pair[0] in (0, 1)
        exterior.append({i: n for i, n in issued.items() if i not in (f, y)})
    return exterior


def measure(lab, chart, key):
    p, _, d, _, _, f, y = lab["sites"]
    books = {int(k): bytes.fromhex(w) for k, w in lab["runs"][key]["words"].items()}
    anchors, counts = report(chart, books, p, d, f)
    return counts, cuts(chart, books, anchors, p, d, f, y, counts)


def forecast(base, q, setting):
    shift, correction = OFFSET[setting]
    cycles, phase = divmod(q + shift - 16, 4)
    return tuple(v + 3 * cycles + correction for v in base[16 + phase])


def check():
    raw = decompress((READER["SOURCE"] / "books.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == READER["DIGEST"]
    stats, first = Counter(), Counter()
    for lab in json.loads(raw):
        chart = {int(i): row for i, row in lab["chart"].items()}
        p, _, d, _, _, f, y = lab["sites"]
        for vertex in (f, y):
            assert {u for u, row in chart.items() if vertex in row[0]} == {
                v for v in chart[vertex][0] if v >= 0
            }
        assert sorted(chart[y][0]) == [-1, -1, f]
        assert set(chart[f][0]) == {p, d, y}
        assert chart[f][0].index(d) < chart[f][0].index(p)
        assert set(lab["runs"]) == {
            f"{a}{b}{name}"
            for a in range(2)
            for b in range(8)
            for name in (*OFFSET, "zero")
        }
        for opening in sorted({key[:2] for key in lab["runs"]}):
            free, exterior = measure(lab, chart, opening + "free")
            for name in (*OFFSET, "zero"):
                if name == "free":
                    counts = free
                else:
                    counts, outside = measure(lab, chart, opening + name)
                    assert outside == exterior
                    stats["joined comparisons"] += len(WINDOW)
                if p == 662994 and opening == "00" and name == "two":
                    assert free[40] == (29, 30) and counts[40] == (31, 31)
                assert all(counts[q] == free[q] for q in range(16, 20))
                signal = {}
                for q in WINDOW:
                    a, b = counts[q]
                    u, v = free[q]
                    signal[q] = (b - a) - (v - u)
                    if name != "zero":
                        assert (a, b) == forecast(free, q, name)
                        stats["pair forecasts"] += 1
                        stats["nonzero"] += int(signal[q] != 0)
                        assert signal[q] == signal[40 + q % 4]
                if name == "zero":
                    first[next(q for q in WINDOW if signal[q])] += 1
    assert stats == {
        "joined comparisons": 8960,
        "pair forecasts": 8960,
        "nonzero": 2880,
    }
    assert first == {65: 4, 66: 8, 67: 8, 68: 8, 69: 4}
    print(stats, first)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
