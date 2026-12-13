"""Independent maximal matching and full branch enumeration."""

import json
from itertools import product
from . import read as r


def test_replay():
    assert r.run() == json.loads(r.OUT.read_bytes())


def test_balances():
    b = {int(k): v for k, v in json.loads(r.ballots.FILE.read_bytes()).items()}
    links, d, c, a = r.chart()
    saved = json.loads(r.OUT.read_bytes())
    for high in (False, True):
        arm = "high" if high else "low"
        strict = saved["events"][arm]["openings"]
        for reverse in (False, True):
            stocks, e = r.setup(links, d, high, reverse)
            # Only initially eligible edges can become strict. Singles
            # produced by an earlier comparison block all later attempts.
            edges = [(i, j) for i in r.DOUBLES for j in b[i][1] if stocks[j] == 0]
            chosen = []
            while edges:
                i, j = max(edges, key=lambda e: r.ballots.priority(b, *e))
                chosen.append([i, j])
                edges = [(x, y) for x, y in edges if x != i and y != j]
            assert sorted(chosen) == sorted(strict)
            terms = [r.repair_terms(stocks[i], stocks[j]) for i, j in strict]
            bills = [0] * 16
            for branch in product(*terms):
                idx = sum(2 ** (3 - j) for j, z in enumerate(branch) if z.flux)
                q = e.copy()
                for (i, j), z in zip(strict, branch, strict=True):
                    q[links.index(tuple(sorted((i, j))))] += (
                        1 if i < j else -1
                    ) * z.flux
                bill = (q.dot(q) - e.dot(e)) / 36
                expected = r.s.Rational(saved["events"][arm]["first_bills"][idx])
                assert bill == (-expected if reverse else expected)
                bills[idx] += 1
            assert bills == [16] * 16
