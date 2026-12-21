"""Re-read all exits from last local prices. Retrospective diagnostic only."""

from collections import Counter, deque
from fractions import Fraction
from hashlib import sha256
import gzip
import json
from math import comb, sqrt
from pathlib import Path

from .nearest import C, D, R, S, coordinates

PATH = Path(__file__).resolve().parent / "row_04" / "pair_inputs.json.gz"
DIST = {(0, 1): 3, (1, 2): 2, (2, 2): 1, (2, 3): 0, (3, 3): -1, (3, 4): -2, (4, 5): -3}


def distances(h, nb):
    d = {h: 0}
    q = deque([h])
    while q:
        i = q.popleft()
        for j in nb[i]:
            if j not in d:
                d[j] = 1 + d[i]
                q.append(j)
    assert Counter(d.values()) == Counter({0: 1, 1: 3, 2: 6, 3: 6, 4: 3, 5: 1})
    return d


def panel():
    raw = gzip.decompress(PATH.read_bytes())
    assert (
        sha256(raw).hexdigest()
        == "f9bdb302ddbef072144dc58c491a621d399dfe626c3e560b3352f84cdd25b441"
    )
    streams = set()
    scores = []
    for group in json.loads(raw).values():
        runs = group["manifest"]["runs"]
        edges = Counter(tuple(r["edge"]) for r in runs.values())
        assert len(edges) == 30 and set(edges.values()) == {4}
        nb = [set() for i in range(20)]
        for i, j in edges:
            nb[i].add(j)
            nb[j].add(i)
        ds = [distances(h, nb) for h in range(20)]
        for key, r in runs.items():
            assert r["delivered"] == 20
            streams.add((r["seed"], r["index"], r["replica"]))
            end = {h: (-1, 6 + int(h in (5, 19))) for h in range(20)}
            for p in group["transfers"][key]:
                for h, v, y in zip(p["homes"], p["versions"], p["after"], strict=True):
                    if v > end[h][0]:
                        end[h] = (v, y)
            assert Counter(y for v, y in end.values()) == Counter({6: 19, 8: 1})
            (winner,) = [h for h, (v, y) in end.items() if y == 8]
            pair = tuple(sorted(ds[i][winner] for i in r["edge"]))
            scores.append(DIST[pair])
    assert len(scores) == len(streams) == 240
    return scores


def evalue_lower(scores, mu):
    # Coefficients of prod(1+t*(1+mu-X_i)) in units of D**degree.
    upper = {-3: -R, -2: -C, -1: -S, 0: 0, 1: S + 1, 2: C + 1, 3: R + 1}
    a = [1]
    for j in scores:
        q = D + mu - upper[j]
        a = [u + q * v for u, v in zip(a + [0], [0] + a, strict=True)]
    n = len(scores)
    lower = sum(Fraction(ak, (n + 1) * comb(n, k) * D**k) for k, ak in enumerate(a))
    return lower.numerator // lower.denominator


def read():
    coordinates()
    scores = panel()
    R0 = sqrt((1 + sqrt(5) / 3) / 2)
    vals = [0, 1 / (3 * R0), 1 / sqrt(3), R0]
    mean = sum((-1 if j < 0 else 1) * vals[abs(j)] for j in scores) / len(scores)
    return dict(
        bins=[scores.count(j) for j in range(-3, 4)],
        mean=round(mean, 10),
        nearest_e_floor=evalue_lower(scores, 576580),
        unbiased_e_floor=evalue_lower(scores, 636560),
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    result = read()
    receipt = Path(__file__).with_suffix(".json")
    if receipt.exists():
        assert json.loads(receipt.read_text()) == result
    print(json.dumps(result, indent=2))
