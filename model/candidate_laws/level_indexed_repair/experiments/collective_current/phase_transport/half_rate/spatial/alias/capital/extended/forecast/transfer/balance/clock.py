"""Finite phase and price checks using integer steps and exact grant units."""

from collections import Counter, defaultdict
from fractions import Fraction as F
from gzip import decompress
from hashlib import sha256
from pathlib import Path
from runpy import run_path
import json

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE / "read.py"))
A = R["A"]
Q = R["Q"]
LATER = "32db72135d3f70a609bcd1421b625b68b59be80918bf461705f35e9e933268a3"


def cases():
    first = decompress(A["FILE"].read_bytes())
    assert sha256(first).hexdigest() == R["DIGEST"]
    later = decompress((HERE / "later.json.gz").read_bytes())
    assert sha256(later).hexdigest() == LATER
    layouts = {n: Q["LAB"]["layout"](n) for n in (202, 5)}
    for early, fresh in zip(json.loads(first), json.loads(later), strict=True):
        level, scan, t, k, branches = early
        assert early[:4] == fresh[:4]
        _, readers, circuits, chart, _ = layouts[level]
        roles = A["roles"](readers, circuits, chart)
        for j, (source, u, v) in enumerate(roles):
            for own in (0, 1):
                history, (log, _) = branches[(1 + j) * own]
                price = tuple(sum(g for paid, g, _ in log if w == paid) for w in (u, v))

                def page(steps):
                    return b"".join(
                        bytes.fromhex(step.get(str(u), "")) for step in steps
                    )

                prefix = page(history)
                if own:
                    tail = fresh[4][j]
                    assert len(tail) == 12
                    for step in tail:
                        R["frame"](chart, step)
                    prefix += page(tail)
                word = R["marks"](prefix, chart, readers[j + 1])
                yield level, scan, t, k, j, own, price, word


def proof():
    # Distinct future signatures are orthogonal. Each phase of the
    # four-cycle spans two supports of unequal conserved means.
    seen = defaultdict(set)
    for bits, s in (("01100", 0), ("10011", 1)):
        for i in range(4):
            seen[bits[i : i + 2] if bits[i] == bits[i + 1] else bits[i : i + 3]].add(s)
    assert set(seen) == {"011", "11", "100", "00"} and all(
        v == {0, 1} for v in seen.values()
    )
    dims = {**dict.fromkeys(seen, 2), "101": 3, "010": 3}
    assert all(any(x != y for x, y in zip(a, b)) for a in dims for b in dims if a != b)
    assert sum(dims.values()) == 14
    for bits in ("01100", "10101"):
        p = 4 if bits == "01100" else 2
        assert all(any(x != y for x, y in zip(bits, bits[d:])) for d in range(1, p))
        assert 2 * (1 - F(1, p)) == (F(3, 2) if p == 4 else 1)
    # 4/p grant spacings produce p-th root phases at a half interval.
    levels = []
    for cycle, s in (("0110", 0), ("1001", 1), ("10", 0), ("10", 1), ("10", 2)):
        p = len(cycle)
        spectrum = [s + F(3, 2) - F(2 * (p - 1), p) + F(4 * i, p) for i in range(p)]
        assert sum(spectrum) / p == F(3, 2) + s
        assert all((e - spectrum[0]) / 4 == F(i, p) for i, e in enumerate(spectrum))
        levels.extend(spectrum)
    assert len(levels) == 14 and min(levels) == 0 and max(levels) == F(9, 2)


# Initial phase and the two deterministic bill readings on the purchase copy.
ASSIGN = {
    ("01100", (2, 2)): ("0110", 0),
    ("10011", (1, 2)): ("1001", 1),
    ("10101", (2, 2)): ("10", 0),
    ("01010", (1, 2)): ("01", 1),
    ("10101", (2, 1)): ("10", 1),
    ("10101", (1, 1)): ("10", 2),
}


def check():
    proof()
    labels = defaultdict(set)
    outcomes = Counter()
    for level, scan, t, k, j, own, price, word in cases():
        prefix = "".join(map(str, word[:5]))
        labels[level, j, scan, k].add((prefix, price))
        cycle, s = ASSIGN[prefix, price]
        assert s == 4 - sum(price)
        assert word[:10] == [int(cycle[i % len(cycle)]) for i in range(10)]
        if own:
            assert cycle == "10"
            deviation = next(
                (i + 11 for i, c in enumerate([*word[10:], None]) if c != 1 - i % 2), 17
            )
            outcomes[level, k, deviation] += 1
            if (level, k, j) == (5, 4, 1):
                assert deviation == 12 and word[10:] == [1, None, None]
            else:
                assert deviation == 17 and len(word) == 16
    assert outcomes == {
        (202, 1, 17): 256,
        (202, 6, 17): 256,
        (5, 1, 17): 256,
        (5, 4, 17): 128,
        (5, 4, 12): 128,
    }
    assert len(labels) == 16 and all(v == set(ASSIGN) for v in labels.values())
    print(
        "First five answers and prices",
        len(ASSIGN),
        "cases in each of",
        len(labels),
        "panels",
    )
    print(
        "First miss per level and starting appointment (17 means all six pass)",
        outcomes,
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
