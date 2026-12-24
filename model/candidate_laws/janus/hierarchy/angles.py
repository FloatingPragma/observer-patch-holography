"""Can a single relabeling-invariant bit on three delivered reports resolve the port Gram matrix?"""

import json
from collections import defaultdict
from itertools import product

from .. import law, network
from .triple import DEN, weight

AXES = (0, 1, 4, 5, 8, 9)
EXTRA = [(0, 3), (1, 2), (4, 7), (5, 6)]
HERE = law.RECORDS / "hierarchy"


def read(seals):
    # No geometry, pole, verdict or opening here.
    for own, _ in seals:
        a, c, b = (r.q for r in own)
        assert a == c
        yield a, b, int(len({(r.x, r.y) for r in own}) == 3)


def experiment(block):
    if block not in (0, 1):
        raise ValueError("Expected block 0 or 1")
    pairs = (list(product(AXES, repeat=2)) + EXTRA)[20 * block : 20 * (block + 1)]
    initial = law.opening(20, 321)
    hist = defaultdict(lambda: [0, 0, 0, 0, 0])
    for poles in product(range(12), repeat=3):
        start = tuple(
            (initial[i][0], tuple(zip((a, a, b), poles, strict=True)))
            for i, (a, b) in enumerate(pairs)
        )
        _, books, _, versions = law.run(0, start, order=2)
        seals = books[19][-1]
        assert versions[19][-1] == 9 and all(row[-1] == seals for row in books)
        for i, (a, b, d) in enumerate(read([seals[h] for h in range(20)])):
            assert (a, b) == pairs[i]
            u, v = weight(start[i][1])
            entry = hist[a, b]
            for j, k in enumerate([d, d * u, d * v, u, v]):
                entry[j] += k
    out = []
    for (a, b), (count, u, v, total, root) in hist.items():
        assert (total, root) == (DEN, 0)
        out.append(
            dict(
                a=a,
                b=b,
                distinct_tapes=count,
                mass=[u, v],
                reading=[DEN - 4 * u, -4 * v],
            )
        )
    (HERE / f"angles{block}.json").write_text(json.dumps(out, indent=2) + "\n")


def check():
    rows = sum([json.loads((HERE / f"angles{i}.json").read_text()) for i in (0, 1)], [])
    assert len(rows) == 40

    def product2(x, y):
        a, b = x
        c, d = y
        return a * c + 5 * b * d, a * d + b * c

    def certificate(g, den):
        for a, b in product(AXES, repeat=2):
            assert g[a, b] == g[b, a]
            if a == b:
                assert g[a, b] == [den, 0]
            products = [product2(g[a, i], g[i, b]) for i in AXES]
            if list(map(sum, zip(*products))) != [2 * den * x for x in g[a, b]]:
                return False
        return True

    gram = {(r["a"], r["b"]): r["reading"] for r in rows}
    unweighted = {(r["a"], r["b"]): [1728 - 4 * r["distinct_tapes"], 0] for r in rows}
    assert certificate(gram, DEN) and not certificate(unweighted, 1728)
    # Chart check only after extracting both tables.
    for a, b in gram:
        s = network.side(a, b)
        parallel = a == b or (a, b) in EXTRA
        assert gram[a, b] == ([DEN * s, 0] if parallel else [0, DEN // 5 * s])
        assert unweighted[a, b] == [s * (1728 if parallel else 576), 0]
    print(
        "36 ordered pairs and 4 antipodes. G^2=2G at exact weights, fails for equal tape counts."
    )
    print([[gram[a, b] for b in AXES] for a in AXES])


if __name__ == "__main__":
    import sys

    if not __debug__:
        raise RuntimeError("Assertions required")
    if sys.argv[1] == "check":
        check()
    else:
        experiment(int(sys.argv[1]))
