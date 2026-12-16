"""Test edge dimensions on the actual neutral active-price histograms."""

from fractions import Fraction as Fr
from itertools import product
import json
from math import prod
from pathlib import Path

from . import regional_null as region

OUT = Path(__file__).with_suffix(".json")


def factor(row, sizes, sign):
    # Constant ln 20 drops out. Exponentiate scores and linear responses.
    return tuple(Fr(d) ** sign / m for d, m in zip(sizes, row, strict=True))


def dimensions(counts, divides=False):
    return product(
        *[[d for d in range(1, m + 1) if not divides or m % d == 0] for m in counts]
    )


def response(f, vector):
    return prod(u**v for u, v in zip(f, vector, strict=True))


def coefficient_check():
    nb = region.nb

    def on(*effects):
        return nb.flat(effects, 128) * region.matched()

    c = on(nb.P[2])
    b = on(nb.P[1])

    def rows(cut):
        g, links = region.STOPS[cut]
        return [on(nb.pull(g, e)) for e in region.count_effects(links)]

    a = rows(1)
    p = rows(0)
    assert 8 * (a[1] + a[2] - p[2]) == -32 * c + 19 * b
    assert p[1] + 2 * p[2] == 2 * b
    assert sum(a[1:], a[0]).is_zero() and sum(p[1:], p[0]).is_zero()


def receipt():
    coefficient_check()
    panel = region.receipt()
    a, b = panel["A"], panel["B"]
    ma, mb = a["blank_out_of_20"], b["blank_out_of_20"]
    assert ma == [7, 9, 3, 1] and mb == [10, 8, 2]
    assert b["R"] == [0, 0, 0]
    subtract = []
    append = []
    equal = []
    for da in dimensions(ma):
        if response(factor(ma, da, -1), a["R"]) == 1:
            subtract.append(da)
        af = factor(ma, da, 1)
        if response(af, a["R"]) != 1:
            continue
        append.append(da)
        for db in dimensions(mb):
            bf = factor(mb, db, 1)
            if response(af, a["V0"]) * response(bf, b["V0"]) == 1:
                equal.append([list(da), list(db)])
                assert len(set(af)) == len(set(bf)) == 1
    assert not subtract and len(equal) == 2
    assert append == [(7, 3 * i, i, 1) for i in (1, 2, 3)]
    proper = [d for d in append if d in dimensions(ma, True)]
    assert proper == [(7, 3, 1, 1), (7, 9, 3, 1)]
    tests = []
    count = 0
    for db in dimensions(mb, True):
        count += 1
        x, y, z = factor(mb, db, 1)
        k = x * z / y**2
        if k == 1:
            assert x == y == z
        if k > 1:
            tests.append((y / x) / k**2)
    assert max(tests) == Fr(125, 128)
    # Compare without rounded logarithms. L=ln(y/x), K=ln(k)>0.
    # R/F>=1/2 needs 16L>=51K. The enclosing windows require
    # 80L>=367K and 16L<=83K simultaneously.
    passing = {}
    for db in dimensions(mb):
        x, y, z = factor(mb, db, 1)
        k = x * z / y**2
        if k == 1:
            assert x == y == z
        if k > 1 and (y / x) ** 16 >= k**51:
            assert (y / x) ** 80 < k**367 or (y / x) ** 16 > k**83
            passing.setdefault(f"{y / x}, {k}", []).append(list(db))
    assert len(passing) == 2
    # An independently weighted nonfactor is outside the stronger bound.
    x, y, z = factor(mb, (3, 3, 1), 1)
    k = x * z / y**2
    assert k == Fr(16, 15) and (y / x) ** 16 > k**51
    return dict(
        manifest=panel["manifest"],
        A=ma,
        B=mb,
        subtractions_passing_A=subtract,
        added_dimensions_passing_A=list(map(list, append)),
        equal_weights=equal,
        factors_A=list(map(list, proper)),
        factor_triples_B=count,
        cases_above_one=len(tests),
        upper_ratio=str(max(tests)),
        nonfactor_exceptions=passing,
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(receipt(), indent=2) + "\n")
