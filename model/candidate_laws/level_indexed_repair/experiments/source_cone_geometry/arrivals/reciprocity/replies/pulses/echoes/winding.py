"""An order test of the unwrapped receipt calibration on a single settlement."""

from fractions import Fraction
import gzip
from hashlib import sha256
from itertools import accumulate, islice
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
B = run_path(str(HERE / "bounds.py"))
T, C, G, R = (B[name] for name in ("T", "C", "G", "R"))
PIN = "3d08d460e8aa4af9c7ce8a73fcaf918888100acddb51c67c04db1bdb3871f72a"
ZERO, HOLD = 119, 560
EXPECTED = {197: (168, 433), 774: (165, 431)}


def archive():
    data = (HERE / "winding.json.gz").read_bytes()
    assert sha256(data).hexdigest() == PIN
    rows = json.loads(gzip.decompress(data))
    assert [(r["seed"], r["reverse"]) for r in rows] == [
        (s, f) for s in (55733, 56503) for f in (False, True)]
    return rows


def instrument(book, u, count):
    """Use only the two pre-registration inputs to forecast the local clock."""
    bits = C["presence"](book, u, G["PAYERS"][u], ZERO+1+count)
    trained = C["calibrate"](bits, ZERO)
    positions = C["table"](trained)
    p = len(positions)
    # The third input is predicted to pay in every gap.
    advance = [1+sum(w[i % len(w)] for w in trained.values()) for i in range(p)]
    total = sum(advance)
    assert (p, total) == EXPECTED[u]
    correction = list(accumulate((total-p*d for d in advance), initial=0))
    assert correction[-1] == 0
    return bits, trained, positions, advance, correction[:-1]


def verify(book, u, count=HOLD):
    bits, trained, positions, advance, correction = instrument(book, u, count)
    p, total = len(advance), sum(advance)
    assert C["transfers"](bits, ZERO, trained, count)
    blocks = R["blocks"]({u: book}, u, True)
    window = list(islice(blocks, ZERO, ZERO+1+count))
    assert len(window) == count+1
    marks, states, paid = {}, {}, [0]
    for k, (got, sent) in enumerate(window):
        marks[next(iter(sent.values()))] = k
        if k:
            assert len(got) == advance[(k-1) % p]
            paid.append(paid[-1]+len(got))
        z = C["read"](bits, trained, ZERO+k, positions)
        assert z == k % p
        assert p*paid[k]+correction[z] == k*total
        state = z, paid[k] % 3
        assert states.setdefault(state, k) == k % (3*p)
    assert len(states) == 3*p
    assert all(v-w == total for w, v in zip(paid, paid[p:]))
    return marks, Fraction(total, p)


def order(books, shared, marks, b):
    """Two independent checks of the cutoff, without any assigned transit time."""
    lower, upper = B["precedence"](books, shared, marks)
    assert lower == [(i, i+4) for i in range(HOLD-3)]
    assert upper == [(j+3, j) for j in range(HOLD-2)]
    dispatch, incoming = T["index"](books, ZERO+1+HOLD)
    main = G["MAIN"]
    for n in (526, 527, HOLD):
        lo = [(i, j) for i, j in lower if j <= n and i <= n]
        hi = [(i, j) for i, j in upper if j <= n and i <= n]
        assert B["interval"](lo, hi) == (Fraction(n-7, n), Fraction(n, n-7))
        for ratio in (b, 1/b, Fraction(1)):
            a = max(i-j*ratio for i, j in lo)
            z = min(r-s*ratio for r, s in hi)
            assert (a < z) == (n == 526 or ratio == 1)
            if ratio == b:
                assert a == -4*b and z == n-(n-3)*b
        # Independently follow the outermost comparison in each direction.
        for leg, start, end in [(main, 0, 4), (main, n-4, n),
                                (main[::-1], 0, 3), (main[::-1], n-3, n)]:
            _, home, waits, _ = T["follow"](leg, ZERO+start, dispatch, incoming, shared)
            assert home == ZERO+end and not any(waits)


def check():
    results = []
    for row in archive():
        books, shared = R["tickets"](row, row)
        marks, rates = {}, {}
        for u in G["ENDS"]:
            marks[u], rates[u] = verify(books[u], u)
        ratio = rates[774]/rates[197]
        order(books, shared, marks, ratio)
        results.append(ratio)
    return results


if __name__ == "__main__":
    if not __debug__:
        sys.exit("Enable assertions.")
    print(check())
