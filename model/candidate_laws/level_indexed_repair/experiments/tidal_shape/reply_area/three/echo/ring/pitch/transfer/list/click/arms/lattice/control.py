"""Check an exact exponential on six measured windows and an alternative final lag."""

from collections import Counter
from fractions import Fraction as Q
from gzip import decompress
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
folder = next(
    (Path(x[len("--lattice=") :]) for x in sys.argv[1:] if x.startswith("--lattice=")),
    HERE,
)
L = run_path(str(folder / "panel.py"))
SHA = "c58b13897990a7d4bfcd5bac0079ff21fc9c04a719529fe4d7284df9c1c36394"

# Key = four endpoint labels. They name a unique opening and three commands.
# Counts solve the six-window constraints. They are supplied, not fitted observations.
COUNTS = {
    "3332": 2,
    "3323": 6,
    "3022": 4,
    "3233": 6,
    "3232": 2,
    "0223": 1,
    "0222": 7,
    "2333": 2,
    "2332": 4,
    "2302": 4,
    "2323": 2,
    "2022": 4,
    "2233": 4,
    "2202": 4,
    "2223": 7,
    "2222": 5,
}


def archive():
    raw = decompress(L["BOOK"].read_bytes())
    assert sha256(raw).hexdigest() == SHA
    response = {}
    for row, case in zip(json.loads(raw), L["cases"](), strict=True):
        pr, k, w, grants, books = row
        assert case == (pr, k, tuple(w))
        labels = "".join(map(str, L["forecast"](k, w)))
        if labels not in COUNTS:
            continue
        b = tuple(map(bytes.fromhex, books))
        assert grants == L["P"]["triggers"](b, pr, w)
        observed = L["C"]["read"](pr, b)
        assert tuple((p == 2) + 2 * (q == 2) for _, _, p, q in observed[::2]) == tuple(
            map(int, labels)
        )
        z = tuple(int(p != q) for _, _, p, q in observed)
        assert response.setdefault(labels, z) == z
    assert response.keys() == COUNTS.keys()
    return response


def law(response, delta):
    counts = COUNTS.copy()
    for code, sign in (("0223", 1), ("2222", 1), ("0222", -1), ("2223", -1)):
        counts[code] += sign * delta
    assert min(counts.values()) >= 0 and sum(counts.values()) == 64
    words = Counter()
    for label, weight in counts.items():
        z = response[label]
        words[z[:6]] += weight
        words[z[1:]] += weight
    assert words.total() == 128
    assert all(words[w] == words[w[::-1]] for w in words)

    def subwords(start, size):
        result = Counter()
        for w, n in words.items():
            result[w[start : start + size]] += n
        return result

    assert subwords(0, 5) == subwords(1, 5)
    assert subwords(0, 1) == {(0,): 64, (1,): 64}
    c = []
    for lag in range(6):
        c.append(sum(Q(n, 128) * (-1) ** (w[0] ^ w[lag]) for w, n in words.items()))
    assert c[:5] == [Q(1, 2**i) for i in range(5)]
    assert c[5] == Q(1 + delta, 32)
    triple = subwords(0, 3)
    assert triple[1, 0, 1] == 0 and subwords(0, 2)[0, 1] == 16
    reflected = sum(
        Q(n, 128) * (1 - 3 * u) * (1 - 3 * w)
        for (u, v, w), n in triple.items()
        if not v
    )
    assert reflected == Q(-1, 4)
    print("Trade", delta, "moments", *[str(i) for i in c], "reflection", reflected)
    return subwords(0, 5)


def ideal():
    # A stationary reversible reference with independent switches of chance 1/4.
    p = {
        (u, v, w): Q(1, 2) * Q(1 if u != v else 3, 4) * Q(1 if v != w else 3, 4)
        for u, v, w in product((0, 1), repeat=3)
    }
    assert p[1, 0, 1] == Q(1, 32)
    assert sum(
        n * (1 - 3 * u) * (1 - 3 * w) for (u, v, w), n in p.items() if not v
    ) == Q(1, 32)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    ideal()
    rows = archive()
    assert law(rows, 0) == law(rows, 7)
