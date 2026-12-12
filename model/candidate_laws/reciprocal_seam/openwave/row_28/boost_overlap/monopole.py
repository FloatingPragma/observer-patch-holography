"""Can loss of fine angular resolution restore the centred lapse identification?"""

from fractions import Fraction as Q
import json
from math import isqrt

from .infer import HERE, display


def check(data, extra=Q()):
    a = [r["reading"][:6] for r in data["rows"][:6]]
    grid = data["grid"]

    def limit(i, j, side):
        x = Q(a[i][j][int(side > 0)], grid) + side * extra
        assert x > 0
        return x

    def weight(i, j, side):
        if i == j:
            return Q(1)
        ratio = (
            limit(i, j, side)
            * limit(j, i, side)
            / (limit(i, i, -side) * limit(j, j, -side))
        )
        fac = 10**12
        x = isqrt(ratio.numerator * fac**2 // ratio.denominator)
        return Q(x + int(side > 0), fac)

    ring = range(1, 6)
    radial = [sum(weight(0, i, k) for i in ring) / 5 for k in (-1, 1)]
    angular = [sum(weight(i, j, k) for i in ring for j in ring) / 25 for k in (-1, 1)]
    floor = radial[0] ** 2
    return dict(
        extra=str(extra),
        pole_mean=display(*radial),
        ring_mean=display(*angular),
        required_minimum=display(floor, floor)[0],
        excluded=angular[1] < floor,
    )


if __name__ == "__main__":
    data = json.loads((HERE / "readings.json").read_text())
    results = [check(data, e) for e in [Q(0), Q(1, 10), Q(1, 4)]]
    assert [r["excluded"] for r in results] == [True, True, False]

    # A genuine unit Gram matrix with two gains and unequal source expenses.
    # Pole e0 and spokes (4 e0 + 3 u)/5 with u = ±e1, ±e2, e3.
    def gram(i, j):
        if i == j:
            return 25
        if min(i, j) == 0:
            return 20
        return 7 if (i - 1) // 2 == (j - 1) // 2 else 16

    control = {
        "grid": 25,
        "rows": [
            {"reading": [[gram(i, j) * (1 + i) * (8 - j)] * 2 for j in range(6)]}
            for i in range(6)
        ],
    }
    test = check(control)
    assert test["ring_mean"][0] <= 0.6544 <= test["ring_mean"][1]
    assert test["pole_mean"][0] <= 0.80 <= test["pole_mean"][1] and not test["excluded"]
    print(json.dumps(dict(observed=results, control=test), indent=2))
