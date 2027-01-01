"""Two populations, the same switch. Audit the common modular-time test."""

from collections import Counter
from fractions import Fraction as F
from gzip import decompress
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
LOCAL = run_path(str(HERE / "read.py"))
D = LOCAL["D"]


def after_writing(cells, books):
    """Remove the first 12 directed payments and compare all remaining door logs."""
    skip = Counter()
    for c in cells:
        for name in ("u", "0", "1"):
            skip[str(c["e" + name])] += 2
            skip[str(c["c" + name])] += 1
            skip[str(c["u" if name == "u" else "r" + name])] += 1
    assert sum(skip.values()) == 24
    return {
        k: tuple(x % 8 for x in bytes.fromhex(v)[skip[k] :]) for k, v in books.items()
    }


def read(lab):
    cells, root = lab["cells"], str(lab["root"])
    counts = Counter()
    templates = {}
    gates = {}
    for name, axis, sign, ticket, flip in D["programs"]():
        for label in D["AXES"]:
            books = lab["records"][name + label]
            doors = after_writing(cells, books)
            assert doors == templates.setdefault((flip, label), doors)
            # First two credits at each gate, with its single intervening issue.
            pair = tuple(bytes.fromhex(books[str(c["g"])])[:3] for c in cells)
            for word in pair:
                assert [x % 8 >= 3 for x in word] == [True, False, True]
            gates.setdefault((axis, sign, flip, label), Counter())[pair] += 1
            counts[axis, sign, flip, label] += (
                LOCAL["observe"](bytes.fromhex(books[root])[:2]) == 1
            )

    for flip in (0, 1):
        g = gates["L", 0, flip, "L"]
        assert len(g) == 4 and set(g.values()) == {2}
        assert all(v == g for k, v in gates.items() if k[2] == flip)

    def positive(weight, flip, label):
        a, b = (counts[x, t, flip, label] for x, t in (("L", 0), ("Z", 1)))
        return (weight * a + (1 - weight) * b) / 8

    table = {}
    for weight in (F(1), F(2, 5)):
        p = positive(weight, 0, "Z")
        assert p == positive(weight, 1, "Z")
        before, after = (positive(weight, f, "L") for f in (0, 1))
        assert (before + after) / 2 == F(3, 4) - p / 2
        assert (before - after) / 2 == weight * F(3, 8)
        assert after == positive(weight, 0, "R")
        assert before == positive(weight, 1, "R")
        assert all(positive(weight, f, "D") == F(1, 2) for f in (0, 1))
        table[p] = before, after
    return table


def check():
    assert LOCAL["check"]() == 768
    raw = json.loads(decompress((HERE / "shared.json.gz").read_bytes()))
    a, b, c = map(read, raw)
    p, q = F(1, 4), F(1, 10)
    assert a == b == c == {p: (1, p), q: (F(17, 20), F(11, 20))}
    assert (1 - q) / q == ((1 - p) / p) ** 2

    # With x the mean cosine of the first phase, the errors are at least
    # (3/8)(1+x) and (3/10)x^2. Locate their crossing without roundoff.
    u = (a[p][0] - a[p][1]) / 2
    v = a[q][0] - a[q][1]
    assert (u, v) == (F(3, 8), F(3, 10))
    for error, below in ((F(129, 1000), True), (F(130, 1000), False)):
        x = error / u - 1
        assert -1 < x < 0
        assert (v * x**2 > error) == below
    return a


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print(check())
