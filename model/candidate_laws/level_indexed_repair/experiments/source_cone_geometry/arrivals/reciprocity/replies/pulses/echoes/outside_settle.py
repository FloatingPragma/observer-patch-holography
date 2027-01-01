"""Two ways to observe the same initial message from outside the instrument."""

from dataclasses import replace
from itertools import product
from pathlib import Path
from random import Random
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
M = run_path(str(HERE / "memory_settle.py"))
B = M["B"]
O = run_path(str(HERE / "outside.py"))
W = O["W"]


def third(base, reference):
    rng = Random(86105)

    def start(h):
        return sum(W[u]-W.get(int(v), 0) for u in W for v in base.near[u, :h[u]])

    zero = start(reference)
    for q in range(9):
        h = base.hand.copy()
        for u in sorted(set(W)-{273, 516}):
            h[u] = rng.randrange(3)
        choices = []
        for a, b in product(range(3), repeat=2):
            h[273], h[516] = a, b
            if (start(h)-zero) % 9 == q:
                choices.append(h.copy())
        selected, = choices
        yield q, 2, selected


def capture():
    path = O["ROUTE"]
    readers = sorted({*path, 522, 527, 539})
    assert not set(readers) & set(W)
    for reverse in (False, True):
        base = B["prepare"](reverse, False)
        stock = base.stock.copy()
        for u, v in zip(path, path[1:]):
            assert v in base.near[u]
        for u in path[1:-1]:
            assert stock[u] == 1
            stock[u] += 1800
            stock[0] -= 1800
        assert stock[0] > 0 and stock.sum() == 51000
        assert min(stock[readers]) >= 1801
        original = list(M["encodings"](base))
        for q, code, hand in original + list(third(base, original[0][2])):
            row = B["settle"](replace(base, stock=stock, hand=hand), readers)
            print(reverse, q, code, row["digest"], flush=True)
            yield dict(reverse=reverse, message=q, code=code, **row)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        sys.exit("Enable assertions. Use --record only for a new archive.")
    B["A"]["save"](HERE / "outside.json.gz", list(capture()), bool(sys.argv[1:]))
