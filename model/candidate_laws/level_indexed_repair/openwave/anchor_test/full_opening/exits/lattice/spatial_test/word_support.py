"""Finite checks for WORD_SUPPORT.md. The probability argument is in that note."""

from collections import Counter
from itertools import pairwise, product
from pathlib import Path
from runpy import run_path


def indices(n):
    words = [x[::-1] + x for x in product((0, 1), repeat=5)]

    def gap(w):
        return min(
            i for i in range(1, 11) if any(w[i:] == u[:-i] for u in words if u != w)
        )

    counts = Counter(gap(w) for w in words)
    assert counts == {2: 2, 3: 4, 4: 10, 5: 10, 6: 6}
    assert sum(map(gap, words)) == 142 > n
    print("Gaps to the next distinct palindrome", counts)


def check(here):
    loops = run_path(str(here.parent / "loops" / "read.py"))
    n = loops["N"]
    indices(n)
    edge = loops["edge"]
    support = {
        edge(u, v) for ring in loops["EXAMPLE"] for u, v in pairwise(ring + ring[:1])
    }
    for seed, tour in loops["tours"]():
        assert len(tour) >= n + 10
        assert len(set(tour[:n])) == n and tour[n : n + 10] == tour[:10]
        # The earlier F=1_{Q>0} detector on two consecutive payments.
        signed = {e: 1 for ring in loops["EXAMPLE"] for e in pairwise(ring + ring[:1])}
        assert set(signed).isdisjoint((v, u) for u, v in signed)

        def sign(e):
            return (1 if e in signed else -1) if edge(*e) in support else 0

        x = [int(sign(a) + sign(b) != 0) for a, b in pairwise(tour)]
        counts = [sum(x[i] * x[i + j] for i in range(n)) for j in range(10)]
        if seed == 1744:
            assert counts == [66] + [42] * 9
            triple = sum(x[i] * x[i + 1] * x[i + 2] for i in range(n))
            assert 66 * triple - 42**2 == -180
        else:
            assert seed == 519 and counts[:3] == [65, 42, 39]
        words = Counter(tuple(x[i : i + 7]) for i in range(n))
        assert len(words) <= n and any(0 < sum(w) < 7 for w in words)
        print(seed, "joint counts", counts, "distinct seven-bit words", len(words))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check(Path(__file__).resolve().parent)
