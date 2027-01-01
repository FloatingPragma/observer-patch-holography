"""Compare signed reports on the free books with a positive transfer at 14 receipts."""
from collections import Counter
from itertools import combinations, product
from pathlib import Path
from runpy import run_path

D = run_path(str(Path(__file__).with_name("delay.py")))
SIGNS = tuple(product((-1, 1), repeat=3))


def parity(book):
    # Between receipts n-2 and n+2 exactly four operations are receipts.
    p = [j for j, op in enumerate(book) if op >= 3]
    return {n: (-1)**(p[n+1] - p[n-3] - 4) for n in range(3, 158)}


def witness(triples):
    return sum(a*c*count for (a, b, c), count in triples.items() if b == 1)


def check():
    fair = Counter(SIGNS)
    assert witness(fair) == 0
    result = {}
    cuts = range(13, 25)

    def score(signal, start=13):
        return tuple(sum(signal[n]*signal[n+k] for n in range(start, start+12))
                     for k in (7, 14, 28, 42))

    for mask, books, _, sent in D["panels"]():
        # A literal reversal would require a repeated payer to be a
        # repeated outlet within a turn. Check the matched contacts.
        back = {v: u for u, v in sent.items()}
        for u in (D["X"], D["E"]["Y"]):
            ops = [j for j, code in enumerate(books[u], 1) if code >= 3]
            payers = [back[u, j][0] for j in ops[12:68]]
            assert sum(len(set(payers[i:i+3])) < 3 for i in range(54)) == 9
            if mask == 19 and u == D["X"]:
                assert payers[5:8] == [D["E"]["Y"], D["H"], D["E"]["Y"]]
        x, y = (parity(books[u]) for u in (D["X"], D["E"]["Y"]))
        assert score(x) == (-4, -4, -4, 12)
        assert score(y) == (0, -4, 4, -4)
        first = next(n for n in range(15, 158) if x[n]*y[n] != x[n-12]*y[n-12])
        for offset in range(-6, 6):
            d = {n: x[n]*y[n+offset] for n in range(13, 120)}
            assert all(x[n+42] == x[n] for n in cuts)
            assert all(y[n+offset+42] == y[n+offset+6] for n in cuts)
            special = offset % 3 == {19: 2, 25: 1, 22: 1, 28: 0}[mask]
            assert score(d) == ((8, 4, -4, -4) if special else (-4, 0, 0, -4))
            triples = Counter((d[n], d[n+14], d[n+28]) for n in cuts)
            assert witness(triples) == (-4 if special else -2)
            if not special:
                assert triples == {(a, b, c): 1 + (a*b*c < 0) for a, b, c in SIGNS}
                for i, j in combinations(range(3), 2):
                    pairs = Counter((t[i], t[j]) for t in triples.elements())
                    assert len(pairs) == 4 and set(pairs.values()) == {3}
                    assert Counter((t[i], t[j]) for t in fair) == {p: 2 for p in pairs}
            if offset == 0:
                result[mask] = first, score(d, 49)[-1]
    return result


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print(check())
