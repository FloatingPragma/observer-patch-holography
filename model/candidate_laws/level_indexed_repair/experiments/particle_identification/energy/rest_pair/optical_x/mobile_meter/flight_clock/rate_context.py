"""An interval comparison that allows the recipient's whole intake to matter."""

from collections import Counter
from itertools import groupby
from pathlib import Path
from runpy import run_path
import sys

R = run_path(str(Path(__file__).with_name("rate_read.py")))
A, W, add, graph, span, D, H, I, T, U = (
    R[k] for k in ("A", "W", "add", "graph", "span", "D", "H", "I", "T", "U")
)


def intakes(chart, books):
    groups = {}
    for address, raw in books.items():
        u = int(address)
        heard = Counter()
        for incoming, block in groupby(bytes.fromhex(raw), lambda op: op >= 3):
            if incoming:
                payers = tuple(chart[u][1][op-3] for op in block)
                for pos, p in enumerate(payers):
                    heard[p] += 1
                    groups[p, u, heard[p]] = payers, pos
    return groups


def passages(chart, homes, books):
    visible = {k: v for k, v in books.items() if int(k) in homes}
    groups = intakes(chart, visible)
    for a, b, delay, payers in A["local_passages"](chart, visible, homes):
        if b in groups:
            yield a, b, (*delay, groups[b]), payers


def train(chart, homes, training):
    earlier = W["archive"]()["pulses"]
    books = [training["pulses"][str(i)] for i in range(700, 708)]
    books.extend(earlier[str(i)] for i in range(194, 212))
    panels = [list(passages(chart, homes, b)) for b in books]
    cal = A["Calibration"](*panels, select=W["thin"])
    g = graph(panels[0])
    unit = span(g, (D, H, 8), (D, H, 9))
    tail = span(g, (T, U, 6), (D, U, 14))
    assert unit and tail
    for u, i in ((U, 7), (I, 11)):
        assert R["check_gap"](g, cal, unit, u, i) == "+"
    return cal, unit, tail


def early(panel, cal, unit):
    # The first H and I replies pay into D. The fourth D payment to I
    # supplies the intermediate receipt. Only these seven equations enter.
    terms = {(a, b): k for a, b, k, _ in panel}
    first, middle, last = (H, D, 1), (D, I, 4), (I, D, 1)
    for u in (U, H, I):
        path = ((D, u, 4), first, middle, last, (D, u, 5))
        row = Counter(terms[a, b] for a, b in zip(path[1:], path[2:]))
        add(row, {terms[first, path[0]]: -1})
        assert cal.implies(add(dict(row), unit, -1))


def predict(chart, homes, books, standards):
    """Infer a difference from the two measured standards, without T's book."""
    assert str(T) not in books
    cal, unit, tail = standards
    panel = list(passages(chart, homes, books))
    early(panel, cal, unit)
    duration = span(graph(panel), (T, U, 1), (D, U, 12))
    assert duration is not None
    diff = add(duration, tail, -1)
    # Every circuit equation has coefficient sum zero. This fixes the
    # only possible multiple of the two-passage unit. Test it exactly.
    n, rem = divmod(sum(diff.values()), 2)
    assert rem == 0 and cal.implies(add(diff, unit, -n))
    return n


def check():
    base = R["load"]("rate")
    chart, homes, _, _ = R["train"](base["training"])
    for k, pair in W["archive"]()["chart"].items():
        assert chart.setdefault(int(k), pair) == pair
    standards = train(chart, homes, base["training"])
    results = Counter()
    runs = R["releases"](R["load"]("divert"), base, (4,), (25, 26, 28, 29))
    for _, _, value, raw, local, _ in runs:
        n = predict(chart, homes, {k: v for k, v in raw.items() if int(k) != T}, standards)
        assert n == ((3, 3, 2, 1, 0, 0)[value] if value >= 0 else 0)
        results[n] += 1
        # A registration offset on D payments immediately followed by T
        # moves the adjacent tick but leaves both measured endpoints alone.
        w = local[U]
        marks = [i for i, op in enumerate(w) if op == 4]
        m = w[:w.index(5)].count(4)
        delayed = [w[i+1:i+2] == bytes([5]) for i in marks]
        assert delayed[m-1] and not delayed[m] and not delayed[11]
    assert results == {0: 240, 1: 32, 2: 48, 3: 64}
    print("All 384 corrected flights: three equal early intervals and four tail durations.")


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:]:
        raise SystemExit("Enable assertions. No arguments needed.")
    check()
