"""Two distinct lag tests on the same observer records. No simulator needed."""

from collections import Counter, defaultdict
from gzip import decompress
from itertools import groupby, product
import json
from pathlib import Path
from runpy import run_path

R = run_path(str(Path(__file__).resolve().parents[1] / "read.py"))
Q = R["Q"]
SIGNS = (-1, 1)
TRIPLES = set(product(SIGNS, repeat=3))
CASES = tuple(product((202, 5), (0, 1)))


def sign(chart, reader, payments, j):
    u, c, p, s = reader
    assert payments and all(3 <= a < 6 for a in payments)
    payers = [chart[u][1][a-3] for a in payments]
    assert sorted(payers) == sorted([(p, s)[j % 2]] + [c]*int(c in payers))
    return 1 if c in payers else -1


def free_records():
    books = Q["load"]()
    for n, scan in CASES:
        _, readers, circuits, chart, _ = Q["LAB"]["layout"](n)
        pairs, primary = Counter(), Counter()
        m = 2*Q["LAB"]["COUNT"][n]
        for key in Q["LAB"]["SETTINGS"]:
            row = books[f"{n}/{scan}"][key]
            pages, _ = Q["validate_release"](chart, circuits, key, row)
            lines = []
            for reader in readers:
                page = pages[reader[0]]
                blocks = [bytes(g) for inc, g in groupby(page, lambda w: w%8 >= 3) if inc]
                lines.append([sign(chart, reader, b, j) for j, b in enumerate(blocks[:m])])
            t = list(zip(*lines, strict=True))
            assert len(t) == m and t[4:] == t[:-4]
            pairs[t[0], t[1]] += 1
            primary[t[0], t[2]] += 1
        assert pairs == primary == Counter(product(TRIPLES, repeat=2))
        print(n, scan, "free", len(pairs), "ordered pairs, period four through", m)


def relay_records():
    # Parent audit checks the digest, matching cuts, bilateral payments and free copies.
    R["audit"]()
    layouts = {n: Q["LAB"]["layout"](n) for n, _ in CASES}
    tables = defaultdict(Counter)
    for n, scan, key, k, copies in json.loads(decompress(R["LAB"]["FILE"].read_bytes())):
        _, readers, circuits, chart, _ = layouts[n]
        targets = [None, circuits[1][-2], circuits[2][-2]]
        for grant, _, changes in copies:
            steps = [R["frame"](chart, d) for d in changes]
            for i in (1, 3):
                for u, *_ in readers:
                    assert steps[i-1][u] and max(steps[i-1][u]) < 3
                x = tuple(sign(chart, r, steps[i][r[0]], (i+1)//2) for r in readers)
                tables[n, scan, k, targets.index(grant)][x] += 1
    return tables


def compare():
    tables = relay_records()
    assert len(tables) == 24
    for n, scan in CASES:
        for k in (1, Q["LAB"]["COUNT"][n]):
            for mode, label in enumerate(("free", "left", "right")):
                table = tables[n, scan, k, mode]
                assert table.total() == 32
                assert all(table[x] == table[tuple(-a for a in x)] for x in TRIPLES)

                def pair(i, j):
                    return Counter((x[i], x[j]) for x in table.elements())

                neighbours = pair(0, 1), pair(1, 2)
                independent = Counter({p: 8 for p in product(SIGNS, repeat=2)})
                assert (neighbours == (independent, independent)) == (mode != 1)
                # C1=0 and positivity predict C2=0, hence half the outer pairs disagree.
                different = tuple(sum(x[i] != x[j] for x in table.elements())
                                  for i, j in ((0, 1), (1, 2), (0, 2)))
                assert different == ((16, 16, 16), (32, 16, 16), (16, 16, 32))[mode]
                print(n, scan, k, label, "disagreements LM MR LR", *different)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    free_records()
    compare()
