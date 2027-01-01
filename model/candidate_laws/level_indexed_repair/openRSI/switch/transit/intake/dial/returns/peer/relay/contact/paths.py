"""Count actual relays between chosen receipts, starting at each receipt anew."""

from collections import Counter
from pathlib import Path
from runpy import run_path

C = run_path(str(Path(__file__).resolve().parents[1] / "challenge.py"))


def spans(w, u, peer, stops):
    # All earlier entries on a book precede the current entry. A receipt
    # also needs the matching issue. Work back only as far as the first stop.
    positions = {}

    def at(x, inc, y):
        k = x, inc, y
        if k not in positions:
            positions[k] = [j for j, p in enumerate(w[x]) if p == (inc, y)]
        return positions[k]

    lo, mid, hi = [at(u, 1, peer)[i - 1] for i in stops]
    best = {}

    def read(x, i):
        if i < 0 or (x == u and i < lo):
            return -1, -1
        if x == u and i == lo:
            return 0, -1
        if (x, i) in best:
            return best[x, i]
        a, b = read(x, i - 1)
        inc, y = w[x][i]
        if inc:
            j = at(y, 0, x)[at(x, 1, y).index(i)]
            p, q = read(y, j)
            if p >= 0:
                a = max(a, p + 1)
            if q >= 0:
                b = max(b, q + 1)
        if x == u and i == mid:
            b = 0
        best[x, i] = a, b
        return a, b

    full, right = read(u, hi)
    return best[u, mid][0], right, full


def flags(word):
    # Signs and partners in the signed book at 170, positions numbered from one.
    early = word[15] == (1, 135) and word[19] == (0, 215)
    late = word[28] == (1, 215) and word[30] == (1, 135)
    return early, late


def lengths(w):
    return (spans(w, 131, 170, (1, 2, 6)), spans(w, 170, 135, (2, 3, 8)))


def check(size):
    rows = Counter()
    data = C["trials"](size) if size in (6, 7) else C["T"]["trials"](size)
    for key, w, r, _ in data:
        a, b = lengths(w)
        assert a == b
        left, right, full = b
        assert left == 6 and right in (24, 26) and full == left + right
        early, late = flags(w[170])
        assert not early and late == (right == 24), key
        assert late == ({44, 50, 71} <= set(map(int, key[2:].split("-"))))
        rows[right] += 1
    assert sum(rows.values()) == {2: 198, 3: 660, 4: 1485, 5: 321, 6: 24, 7: 24}[size]
    print(size, rows, flush=True)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    for size in (6, 7, 5, 3, 4, 2):
        check(size)
