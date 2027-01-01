"""Test the two fixed readings through their first divergent predictions."""
from fractions import Fraction as F
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
D = run_path(str(HERE / "check.py"))
A = D["A"]
X, Y = D["PAIR"]
H = (-5, -4)
DIGEST = "294fe491b12837fa6245298eefcd64bd32739ae1f1fcf61e831a6c2990afee96"


def check():
    old = {tuple(key): panel for key, panel in A["read"](HERE / "later.json.gz", D["LATER"])}
    results = {}
    for (mask, desc), trials in A["read"](HERE / "extension.json.gz", DIGEST):
        assert not desc and trials[0] == trials[1]
        books, marks = A["R"]["decode"](trials[0])
        prior, seen = A["R"]["decode"](old[mask, desc])
        assert all(books[x][:len(w)] == w for x, w in prior.items())
        assert all(row[:len(w)] == w for w, row in zip(seen, marks, strict=True))
        ranks, sent = A["L"]["LEDGER"](books)
        A["C"]["reports"](books, sent, [(Y, X, marks)])
        who, paths = A["order"](books, ranks, sent)
        assert all((i, 159) in paths for i in range(85))
        g = {u: 75 if u in (H, X) else 74 for u in who}

        def fits(cap, steps, error):
            return D["offsets"](D["bounds"](who, paths, cap, steps, error))

        def before(src, i, dst, j):
            assert paths[who.index(dst), j][who.index(src)] >= i

        stop = 101 if mask == 19 else 99
        # Each longer test retains all preceding receipt inequalities.
        assert fits(stop-1, g, F(145, 298))
        assert not fits(stop, g, F(145, 298))
        assert fits(159, {}, F(1, 2))
        if mask == 19:
            before(H, 101, X, 100)
            before(X, 9, H, 8)
            before(X, 74, Y, 74)
            before(X, 102, Y, 102)
            before(Y, 79, X, 77)
            assert marks[0][101] == 102
        else:
            before(X, 100, Y, 99)
            before(Y, 4, X, 4)
            assert marks[0][98] == 100
        results[mask] = stop
    assert results == {19: 101, 25: 99}
    return results


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print(check())
