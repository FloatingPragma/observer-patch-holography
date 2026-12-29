"""Verify the priced catches, reciprocal fractions and the common observer's clock gates."""

from collections import Counter
from fractions import Fraction
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
PRIOR = run_path(str(HERE.parent / "read.py"))


def load(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def tickets(words, chart):
    sends, receives = Counter(), Counter()
    histories = [[] for _ in words]
    for u, raw in enumerate(words):
        for w in bytes.fromhex(raw):
            assert 0 <= w < 6
            if w < 3:
                v = chart[u][0][w]
                sends[u, v] += 1
                histories[u].append((1, v))
            else:
                v = chart[u][1][w - 3]
                receives[v, u] += 1
                histories[u].append((0, v))
    assert sends == receives
    return sends, histories


def verify(data, cut, path, dst, tick, extra=False):
    words, (price, assay) = data["books"][cut]
    chart = data["chart"]
    sent, histories = tickets(words, chart)
    assert sent[12, 6] == tick
    if tick == 3:
        assert histories[6] == [(0, 12)] * 3
    assert all(s in (*range(6), 12) for s, _ in sent)
    assert all(v >= 6 for v in chart[12][0])
    predicted = [[] for _ in words]
    for u, v in zip(path, path[1:]):
        predicted[u].append((1, v))
        predicted[v].append((0, u))
    for u in range(len(words)):
        if u != 12:
            assert [event for event in histories[u] if event != (0, 12)] == predicted[u]
    receipt = bool(path and path[-1] == dst)
    assert price == int(not (receipt or extra))
    paid, _ = tickets(assay, chart)
    assert paid.total() == 1
    ((payer, _),) = paid
    assert payer == dst
    return 1 - price


def inspect(level):
    filename = f"level{level}.json.gz"
    data, old = load(HERE / filename), load(HERE.parent / filename)
    assert data["names"][:15] == old["names"] and len(data["trials"]) == 320
    old_books = [PRIOR["book"](w, old["chart"], 16)[0] for w in old["books"]]
    totals = [[0, 0], [0, 0]]
    for j, tree in enumerate(PRIOR["roots"]()):
        for arm, (src, dst) in enumerate(((2, 9), (3, 8))):
            old_id = old["runs"]["science-first"][6 * j + src]
            _, path = PRIOR["strand"](old_books[old_id], tree, src)
            for idx, (tick, prefix) in enumerate(((3, path[:3]), (16, path))):
                totals[arm][idx] += verify(
                    data, data["trials"][j][arm][idx], prefix, dst, tick
                )
    for src, dst in ((2, 9), (3, 8)):
        for control in ("blank", "funded"):
            for cut, tick in zip(
                data["controls"][f"{src}/{control}"], (3, 16), strict=True
            ):
                extra = control == "funded"
                assert verify(data, cut, [], dst, tick, extra) == int(extra)
    assert totals == [[21, 56], [55, 56]]
    return totals


if __name__ == "__main__":
    assert __debug__
    assert inspect(1) == inspect(202)
    forward, reverse = Fraction(21, 56), Fraction(55, 56)
    assert reverse - forward == Fraction(17, 28)
    # Uniform additive count tolerance allowing the ratios to just meet.
    error = Fraction((55 - 21) * 56, 2 * 56 + 55 + 21)
    assert (21 + error) / (56 - error) == (55 - error) / (56 + error)
    print(
        f"Reciprocal early fractions {forward} and {reverse}; difference {reverse - forward}."
    )
    print(
        f"Equal ratios require at least {error} counts of error in one of the four totals."
    )
