"""How many other remote listeners can attest the same three-receipt work price?"""

from collections import Counter
from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
M = run_path(str(HERE / "remote.py"))
X = M["X"]
D = X["DOORS"]
SITES = X["SITES"]


def counts(page):
    return [sum(op >= 251 for op in bytes.fromhex(page.get(str(j), ""))) for j in SITES]


def check():
    raw = decompress((HERE / "remote.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == M["DIGEST"]
    tally = Counter()
    shared = []
    for seed, first, cases, tests in json.loads(raw):
        if seed == 4 or not cases:
            continue
        bids = {
            tuple(p): counts(z[0]) if z else [0] * 38
            for p, z, _ in tests
            if len(p) == 1
        }
        slots, _, _ = X["initial"](seed, 0, first)
        for u in SITES:
            m = {tuple(p): counts(z[u]) for p, _, z in tests}
            cap = [max(m[v,][i] for v in SITES) for i in SITES]
            total = [max(m[v,][i] + bids[v,][i] for v in SITES) for i in SITES]
            for a, b in cases:
                if u in (16, a, b):
                    continue
                exact = {i for i in SITES if m[()][i] < 3 and cap[i] < 3 <= m[a, b][i]}
                if 16 not in exact:
                    continue
                excluded = {j for k in (a, b, 16, u) for j in (k, k ^ 1, *D[k])}
                others = sorted(exact - excluded)
                robust = [w for w in others if total[w] < 3]
                tally["original"] += 1
                tally["at least one"] += bool(others)
                tally["all timings"] += bool(robust)
                tally["both"] += bool(robust and total[16] < 3)
                if total[16] < 3 and 13 in robust:
                    shared.append((seed, a, b, u))
                if (seed, a, b, u) in ((355, 32, 35, 0), (186, 32, 35, 17)):
                    pages = next(r[u] for p, _, r in tests if p == [a, b])
                    assert 13 in robust
                    assert all(m[v][13] < 3 for v in ((a, a), (b, b)))
                    assert set(D[13]).isdisjoint(D[16])
                    for j in (13, 16):
                        contacts = [
                            slots[j][op - 251]
                            for op in bytes.fromhex(pages[str(j)])
                            if op >= 251
                        ]
                        base = sum(op % 8 >= 3 for op in bytes.fromhex(first[str(j)]))
                        row = [
                            m[t][j] for t in ((), (a,), (b,), (a, b), (a, a), (b, b))
                        ]
                        print(seed, j, base, contacts, row, cap[j], total[j])
                        if j == 13:
                            assert base == (93 if seed == 355 else 92)
                            assert contacts == (
                                [14, 2, 22] if seed == 355 else [22, 14, 2]
                            )
                            assert row == (
                                [0, 2, 0, 3, 2, 0]
                                if seed == 355
                                else [0, 0, 0, 3, 1, 0]
                            )
                            assert total[j] == 2
    assert tally == {"original": 33, "at least one": 31, "all timings": 15, "both": 2}
    assert shared == [(186, 32, 35, 17), (186, 32, 35, 26)]
    print(tally)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
