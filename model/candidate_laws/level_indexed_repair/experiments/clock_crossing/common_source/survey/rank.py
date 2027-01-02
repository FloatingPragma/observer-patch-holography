"""Audit the fourteen readers and certify the strict and binned range tests."""

from collections import Counter
from hashlib import sha256
from itertools import product
import json
import lzma
from pathlib import Path
from runpy import run_path


HERE = Path(__file__).resolve().parent
V = run_path(str(HERE / "verify.py"))
A, P, R = V["A"], V["P"], V["R"]
SHA = "5544988c657b96e7a4993f9ca98eb636d256f9938df777ae67915425446f3c0f"
X = (2, 4, 6, 22, 0, 34, 8)
Y = (1, 5, 19, 33, 11, 25, 15)
TABLE = ("1333333", "1533333", "3353333", "3555333", "5135133", "5533353", "3133315")
# For each diagonal find a tie in this row with a reversed comparison in another.
REVERSE = ((0, 5), (6, 19), (4, 5), (34, 1), (8, 25), (6, 19), (6, 19))
# A post hoc alternative with continuous ranges underneath the three bins.
POINTS = (
    (440, -658, -23),
    (520, -684, 139),
    (275, -688, -356),
    (-672, 908, 376),
    (-712, 692, -15),
    (69, 718, -691),
    (38, -683, -278),
    (310, 225, 417),
    (-676, -285, 178),
    (360, 292, 337),
    (921, 69, -548),
    (36, 181, 374),
    (-462, -253, 213),
    (381, 366, 201),
)


def load():
    raw = lzma.decompress((HERE / "rulers.json.xz").read_bytes())
    assert sha256(raw).hexdigest() == SHA
    return json.loads(raw)


def certificate(values):
    """Integer checks for the rank proof in RANK.md and the competing sensor."""
    assert len(set(X+Y)) == 14
    for i, (x, y, (u, v)) in enumerate(zip(X, Y, REVERSE, strict=True)):
        diag = values[x, y]
        assert diag in (1, 5) and values[x, v] == 3
        assert (values[u, y]-values[u, v])*(diag-3) < 0
        assert all(values[x, z] == 3 for z in Y[i+1:])
    for i, j in product(range(7), repeat=2):
        a, b = POINTS[i], POINTS[j+7]
        square = sum((p-q)**2 for p, q in zip(a, b, strict=True))
        assert 0 < square and square not in (1000**2, 1200**2)
        assert values[X[i], Y[j]] == 1+2*(square > 1000**2)+2*(square > 1200**2)


def older_pairs():
    """Square roots of the two previous tables fit one Euclidean configuration."""
    nodes = V["G"]["ORDER"]
    point = {nodes[0]: 0}
    for i, u in enumerate(nodes[1:]):
        point[u] = point[nodes[i]] ^ (1 << (i % 5))
    for k, (u, v) in enumerate(((6, 9), (9, 4), (4, 17)), 5):
        point[v] = point[u] ^ (1 << k)
    for i, j in product(range(10), repeat=2):
        d = abs(i-j)
        assert (point[nodes[i]] ^ point[nodes[j]]).bit_count() == min(d, 10-d)
    for i, u in enumerate(P["X"]):
        for j, v in enumerate(P["Y"]):
            assert (point[u] ^ point[v]).bit_count() == P["PREDICTION"][i][j]


def score(d, flip, plan):
    assert d["law"] == "level_indexed_repair/0.1"
    assert d["options"] == dict(level=0, seed=63456, stock=4,
                                placement=1, reverse_priority=flip)
    assert d["names"] == [[str(u//2), u % 2] for u in range(38)]
    opening, paid = A["tape"](d["opening"]), A["tape"](d["paid"])
    A["match"](d, opening)
    pulse = plan["pulses"][1]
    assert V["paid"](d, paid, opening, pulse["grants"]) == pulse["turns"]
    assert V["credits"](paid) == pulse["credits"]
    cuts = V["credits"](opening)
    full = [a+b for a, b in zip(opening, paid, strict=True)]
    _, rebuilt = R["columns"](d, full)
    control = Counter()
    measured = {}
    total = 0
    for row, (x, y) in zip(d["registers"], product(X, Y), strict=True):
        assert row["pair"] == [x, y]
        goal = int(TABLE[X.index(x)][Y.index(y)])
        assert goal == plan["distance"][x][y]
        for (u, v), (here, there) in zip(((x, y), (y, x)),
                                         (row["columns"], row["columns"][::-1]), strict=True):
            assert here == [r[v] for r in rebuilt[u][1:]]
            total += len(here)
            a, b = cuts[u], cuts[v]
            for j in (1, 2, 3):
                mark = j*len(plan["graph"][u])
                try:
                    old = P["trip"](opening[u], mark, here[:a], there[:b], 0, 0)
                except StopIteration:
                    control["missing"] += 1
                else:
                    control["issues"] += int(old[2] == 3*goal)
                    control["groups"] += int(old[3] == goal)
                    control["both"] += int(old[2:] == (3*goal, goal))
                result = P["trip"](paid[u], mark, here[a:], there[b:], a, b)
                assert result[2:] == (3*goal, goal)
                measured[u, v, j] = result[3]
    assert len(measured) == 294
    certificate({(x, y): measured[x, y, 1] for x, y in product(X, Y)})
    return total, control


def check():
    older_pairs()
    plan = V["read"]("forecast")
    total = 0
    for flip, data in zip((False, True), load(), strict=True):
        n, control = score(data, flip, plan)
        assert (n, control) == (19383, Counter(issues=227, groups=274, both=227))
        print("reversed priority", flip, "reports", n, "opening", control)
        total += n
    return total


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print("native foreign credits", check())
