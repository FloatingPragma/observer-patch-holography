"""Read the two collector imbalances on every phase of the alternating run."""

from collections import deque
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE.parent / "rate_transfer.py"))
D, S = R["D"], R["S"]
DIGEST = "196386d8e023be701743cd8c8db9069e82018f66969e969b2826a74fbf356363"
LEAVES = (19, 40)


def split(key, trial):
    """Follow the sole surplus to collection using recorded entries only."""
    rev, _, _, cmd, _, _ = key
    block, grouped, hands, words = trial
    assert block == [3, 10] and not grouped and hands == list(S["START"][cmd])
    books = {u: deque(bytes.fromhex(w)) for u, w in zip(D, words, strict=True)}
    hits = []
    for donor in block * 520:
        u = donor
        pair = [0, 0]
        while u:
            k = books[u].popleft()
            assert k < 3
            v = D[u][k]
            if v:
                receipt = books[v].popleft()
                assert receipt == 3 + S["SLOTS"][rev, v].index(u)
            elif u in LEAVES:
                assert k in (0, 1)
                pair[LEAVES.index(u)] = 1 - 2 * k
            u = v
        hits.append(tuple(pair))
    assert not any(books.values())
    assert hits == hits[:40] * 26
    return hits


def gram(rows):
    """Return unnormalised second moments in order 19², 19×40, 40²."""
    x, y = zip(*rows)
    assert sum(x) == sum(y) == 0
    return sum(a * a for a in x), sum(a * b for a, b in rows), sum(b * b for b in y)


def compare(z, cmd):
    def sums(width, starts):
        return gram([tuple(map(sum, zip(*z[i : i + width]))) for i in starts])

    def lag(k):
        return tuple(
            sum(z[i][p] * z[i + k][q] for i in range(40))
            for p, q in ((0, 0), (0, 1), (1, 0), (1, 1))
        )

    assert lag(0) == (4, 0, 0, 4)
    table = [sums(n, range(40)) for n in range(1, 41)]
    products = [0, 0, 0, 0, 0, -1] if cmd else [0, -2, -4, -7, -10, -11]
    assert table[:6] == [(4 * n, cross, 4 * n) for n, cross in enumerate(products, 1)]
    assert table[6][::2] == (26, 26)
    assert table[39] == (0, 0, 0)
    # Keep the disjoint comparison separate from sampling every phase.
    assert sums(4, range(0, 40, 4)) == (4, -1, 4)
    assert sums(5, range(0, 40, 5)) == (4, 0 if cmd else -2, 4)
    if cmd:
        assert lag(1) == lag(2) == lag(4) == (0, 0, 0, 0)
        assert lag(3) == (0, -2, 2, 0)
        assert lag(5) == (0, -1, 0, 0)
        for sign in (-1, 1):
            cols = [[a + sign * b for a, b in z[k : k + 40]] for k in range(6)]
            assert all(sum(c) == 0 for c in cols)
            for i, column in enumerate(cols):
                for j, other in enumerate(cols[: i + 1]):
                    dot = sum(a * b for a, b in zip(column, other))
                    assert dot == (8 if i == j else -sign if i - j == 5 else 0)
    else:
        assert lag(1) == (0, -2, 0, 0)
    return table[:6]


def check():
    rows = R["read"](HERE / "records.json.gz", DIGEST)
    assert [key for key, *_ in rows] == [
        [rev, 0, 0, cmd, 113, 118] for rev in (False, True) for cmd in (0, 1)
    ]
    for key, *trials in rows:
        (trial,) = (t for t in trials if t[:2] == [[3, 10], False])
        z = split(key, trial)
        table = compare(z, key[3])
        print("command", key[3], "reverse", key[0], "40 times covariance", table)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    check()
