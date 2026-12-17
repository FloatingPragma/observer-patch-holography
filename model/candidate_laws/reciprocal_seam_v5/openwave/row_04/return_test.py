"""Integer arithmetic for late returns on every simple central route."""

import json
from collections import Counter, defaultdict
from fractions import Fraction
from itertools import pairwise, permutations
from pathlib import Path

from ..echo import pilot, survey

HERE = Path(__file__).resolve().parent
ROUNDS = 12


def records(length, order, start):
    """One colour differs, all charges agree. The common phase drops out."""
    vector = [(int(k == start), 0) for k in range(length)]
    den = 1
    result = []
    for turn in range(ROUNDS + 1):
        numer = [x * x + y * y for x, y in vector]
        assert sum(numer) == den * den
        result.append(
            (
                vector[start],
                den,
                Fraction(numer[start], den**2),
                1 - Fraction(sum(v * v for v in numer), den**4),
            )
        )
        if turn == ROUNDS:
            break
        for i in order:
            x, y = vector[i]
            a, b = vector[i + 1]
            vector = [(2 * u, 2 * v) for u, v in vector]
            vector[i] = (x + y + a - b, y - x + a + b)
            vector[i + 1] = (x - y + a + b, x + y - a + b)
            den *= 2
    return result


def four():
    minimum = Fraction(1)
    table = []
    for order in permutations(range(3)):
        for start in range(4):
            rows = records(4, order, start)
            assert rows[-1][:2] == ((rows[-1][1], 0), rows[-1][1])
            gaps = [row[3] for row in rows]
            minimum = min([minimum] + [max(a, b) for a, b in pairwise(gaps)])
            table.append(
                [
                    "".join(map(str, order)),
                    start,
                    [str(row[2]) for row in rows],
                    [str(v) for v in gaps],
                ]
            )
    return {"least_two_stop_gap": str(minimum), "order_start_homeprob_gap": table}


def report():
    census = defaultdict(Counter)
    for route in survey.routes():
        n = len(route)
        order = [i for i, _ in pilot.chain(route)]
        rows = records(n, order, 0)
        census[n][rows[-1][2]] += 1
    return {
        "manifest": pilot.c.PIN,
        "end_return_per_length": {
            str(n): {str(p): count for p, count in census[n].items()}
            for n in sorted(census)
        },
        **four(),
    }


if __name__ == "__main__":
    print(json.dumps(report(), indent=2))
