"""A second exact search of the positive sector using additive triple costs."""

import argparse
import json
from fractions import Fraction as F
from itertools import combinations
from pathlib import Path

import networkx as nx

from ..released_field.complete_sphere import MANIFESTS, enrollment, require
from .verify import resistances

HERE = Path(__file__).resolve().parent


def verify(g, R, d, cap):
    T = int(cap * d * 54)
    contenders = []
    total = 0
    for p in g:
        row = R[p]
        terms = [
            (3 * (row[a] + row[b] + row[c]) + R[a][b] + R[a][c] + R[b][c], (a, b, c))
            for a, b, c in combinations(set(g) - {p}, 3)
        ]
        # Any two other disjoint triples pay at least twice the cheapest triple.
        ceiling = T - 2 * min(terms)[0]
        pool = sorted(t for t in terms if t[0] <= ceiling)
        total += len(pool)
        for j, (a, A) in enumerate(pool):
            if 3 * a > T:
                break
            for k in range(j + 1, len(pool)):
                b, B = pool[k]
                if a + 2 * b > T:
                    break
                if not set(A).isdisjoint(B):
                    continue
                for h in range(k + 1, len(pool)):
                    c, C = pool[h]
                    if a + b + c > T:
                        break
                    if set(A + B).isdisjoint(C):
                        x = A + B + C
                        contenders.append(
                            (
                                F(a + b + c, 54 * d),
                                x + (p,),
                                nx.is_connected(g.subgraph(x)),
                            )
                        )
    return total, sorted(contenders)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", required=True, type=Path)
    args = parser.parse_args()
    graph = enrollment(args.archive)
    receipt = json.loads((HERE.parent / "charged_floor/readings.json").read_bytes())
    require(receipt["level1_manifest_sha256"] == MANIFESTS["level1"], "Wrong chart")
    R, den = resistances(graph)
    target = F(receipt["minimum_work"])
    size, rows = verify(graph, R, den, target)
    require(
        min(q for q, _, connected in rows if not connected) == target,
        "Disconnected floor",
    )
    require(
        min(q for q, _, connected in rows if connected) == F(receipt["source_work"]),
        "Connected floor",
    )
    print(size, [(str(q), x, k) for q, x, k in rows])
