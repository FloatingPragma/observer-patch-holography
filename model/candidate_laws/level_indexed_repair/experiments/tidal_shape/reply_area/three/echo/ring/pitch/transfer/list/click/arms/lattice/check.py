"""Local records, exact path weights and the obstruction to a positive half-step."""

from collections import Counter
from fractions import Fraction as F
from gzip import decompress
from hashlib import sha256
import json
from math import prod
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
E = run_path(str(HERE / "extend.py"))
L = E["L"]
P = L["P"]
C = L["C"]
FORECAST = "ef4f1ff04fbe00e00b8250793ad262af704c84cfc078b664ae40c2ccdb537af8"
BOOKS = "c58b13897990a7d4bfcd5bac0079ff21fc9c04a719529fe4d7284df9c1c36394"


def audit(full):
    assert L["freeze"]() == FORECAST
    raw = decompress(L["BOOK"].read_bytes())
    assert sha256(raw).hexdigest() == BOOKS
    paths = {}
    for row, case in zip(json.loads(raw), L["cases"](), strict=True):
        pr, k, w, log, books = row
        w = tuple(w)
        assert (pr, k, w) == case
        books = tuple(bytes.fromhex(b) for b in books)
        assert len(log) == 12 and P["triggers"](books, pr, w) == log
        result = L["decode"](k, w, books)
        obs = C["read"](pr, books)[::2]
        for (d8, d23, p, q), b in zip(obs, result, strict=True):
            assert b == (p == 2) + 2 * (q == 2)
            assert d8 == (3 if q == 4 else 1) and d23 == 4 - d8
        if full:
            expected, gates = P["simulate"](L["OPEN"][k], w, pr)
            assert expected == books
            by_slot = [[] for _ in range(6)]
            for half, who in gates:
                n = (half + 1) // 2
                j = (n + 32) // 64
                assert 1 <= j <= 6 and -11 <= n - 64 * j <= 18
                by_slot[j - 1].extend(who)
            assert all(
                sorted(slot) == sorted(pair)
                for slot, pair in zip(by_slot, L["pairs"](w), strict=True)
            )
        rec = tuple(result)
        assert rec == paths.setdefault((k, w), rec)
    assert len(paths) == len(set(paths.values())) == 4**4
    print("512 runs, 2048 pairs, 256 different four-reading paths")
    return paths


def sign(j, x):
    return (-1) ** ((j & x).bit_count())


def channel(paths, counts, lam):
    probs = [F(n, sum(counts)) for n in counts]
    p = Counter()
    for (_, w), r in paths.items():
        p[r] += prod(probs[v] for v in w) / 4
    assert sum(p.values()) == 1
    for r, b in p.items():
        assert (
            b
            == p[r[::-1]]
            == prod(probs[i ^ j] for i, j in zip(r[:-1], r[1:], strict=True)) / 4
        )
    for j in range(4):
        for x in range(4):
            assert sum(probs[x ^ y] * sign(j, y) for y in range(4)) == lam[j] * sign(
                j, x
            )
        for d in range(4):
            for m in range(4):
                assert sum(b * sign(j, r[0]) * sign(m, r[d]) for r, b in p.items()) == (
                    lam[j] ** d if j == m else 0
                )
    for j in range(1, 4):
        assert lam[j] ** 2 != 2 * lam[j] ** 2 - 1

    def marginal(j):
        h = Counter()
        for r, b in p.items():
            h[tuple(sign(j, x) for x in r)] += b
        return h

    print("Counts", counts, "eigenvalues", " ".join(map(str, lam)))
    return tuple(marginal(j) for j in (1, 2, 3))


def compare(paths):
    x, y = F(1, 2), F(3, 4)
    joint = channel(paths, (5, 2, 1, 0), (1, x, y, F(1, 4)))
    free = channel(paths, (21, 7, 3, 1), (1, x, y, x * y))
    assert joint[:2] == free[:2] and joint[2] != free[2]
    # Reversible, with a negative reflected product even though each marginal passes.
    channel(paths, (2, 3, 3, 0), (1, F(1, 4), F(1, 4), -x))
    # The opposite-corner entry of the positive square root is negative.
    assert F(7, 10) ** 2 < x and F(4, 5) ** 2 < y and F(7, 10) + F(4, 5) == F(3, 2)
    print("Matched one-station laws. Joint lag-one moments 1/4 and 3/8.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    compare(audit("--full" in sys.argv))
    E["prove"]()
