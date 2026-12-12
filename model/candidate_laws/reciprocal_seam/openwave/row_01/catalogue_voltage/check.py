"""On the registered level-202 contact keep all weak labels out of the opening preparation."""

from collections import Counter
from fractions import Fraction as Q
from itertools import combinations
import json
import sys

import sympy as sp

from model.candidate_laws.reciprocal_seam.electric import repair_terms, swap_term
from model.candidate_laws.reciprocal_seam.openwave.row_26.catalogue_source.opening import (
    price,
)

OFFSET = 1360240000
A, B = 1572, 1575
BLOCK = {1240, 1592}
PIN = "c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac"


def chart(mounted):
    report = price.run(mounted)
    assert json.loads(json.dumps(report)) == json.loads(
        (price.HERE / "readings.json").read_bytes()
    )
    assert report["manifest_sha256"] == PIN
    case = report["cases"][1]
    assert case["partners"] == [A + OFFSET, B + OFFSET]
    assert (case["receiver"][0], case["receiver"][3]) == (OFFSET + 1243, OFFSET + 1240)
    assert Q(case["electric_step"]) == Q(-1, 3)
    data = json.loads((price.HERE / "sample.json").read_bytes())[1]
    key = {r[0]: r[1] - OFFSET for r in data}
    inside = {int(s) - OFFSET for s in case["census"]["levels"]}
    g = {
        key[i]: {key[j] for j, t in zip(near, states) if t != 3}
        for i, _, near, _, states, _ in data
        if key[i] in inside
    }
    assert g[A] == BLOCK | {B} and len(g) == 20
    # Independent solve from the neighbour lists. Outside the 20 indices
    # set the potential to zero. Check the equation at the rim as well.
    ids = sorted(g)
    m = sp.Matrix(
        [[len(g[i]) if i == j else -int(j in g[i]) for j in ids] for i in ids]
    )
    rhs = sp.Matrix([int(i == A) - int(i == B) for i in ids])
    x = dict(zip(ids, map(Q, m.inv() * rhs)))
    rim = set().union(*g.values()) - inside
    for j in rim:
        assert sum(x[i] for i in g if j in g[i]) == 0
    assert x[A] - x[B] == Q(145, 204) and x[A] == Q(29, 204)
    level = {i: (v - x[A]) * 204 for i, v in x.items()}
    assert all(v.denominator == 1 for v in level.values())
    levels = {i: int(v) for i, v in level.items()}
    assert all(
        Q(case["census"]["levels"][str(OFFSET + i)]) == Q(v, 204)
        for i, v in levels.items()
    )
    return report, g, levels


def candidates(g, levels, doubles):
    ds = set(doubles)
    need = set().union(*(g[i] for i in ds)) - ds - {B}
    assert all(B not in g[i] for i in ds - {A})
    available = set(g) - ds - {B} - need
    for extra in combinations(sorted(available), 3 * len(ds) - len(need)):
        colours = need | set(extra)
        assert all(j in ds | colours or (i, j) == (A, B) for i in ds for j in g[i])
        z = sum(levels[i] for i in colours) - 3 * sum(levels[i] for i in ds)
        yield tuple(sorted(colours)), Q(z, 204)


def comparison(v, t):
    w = Q(3) * t
    price_shift = w * (2 * v + w) / 36
    return price_shift, -w / 9


def signal(v, t):
    a, b = comparison(v, t), comparison(v, 1 - t)
    return ((a[0] + b[0]) / 2, (a[1] + b[1]) / 2, (a[1] ** 2 + b[1] ** 2) / 2)


def run(mounted=False):
    report, g, levels = chart(mounted)
    out = {}
    assert swap_term(6, 0).flux == 3
    native = repair_terms(6, 0)
    assert Counter(w.flux for w in native) == {0: 2, 3: 2} and all(
        abs(Q(w.amplitude)) == Q(1, 2) for w in native
    )
    for other in (None, 1240, 1592):
        ds = [A] if other is None else [A, other]
        rows = dict(candidates(g, levels, ds))
        centered = []
        for cs, v in rows.items():
            # Test the parent independently of any weak level.
            if (v + swap_term(6, 0).flux) ** 2 == v * v:
                assert v == -Q(3, 2)
                centered.append(cs)
                assert (
                    sum(
                        Q(t.amplitude) ** 2 * (2 * v + t.flux) * t.flux / 36
                        for t in native
                    )
                    == 0
                )
                assert sum(
                    Q(t.amplitude) ** 2 * (-Q(t.flux) / 9) ** 2 for t in native
                ) == Q(1, 18)
        zeros = {}
        for t in (Q(0), Q(1, 4), Q(1, 2), Q(1, 6), Q(1, 3), Q(-1, 6), Q(-1, 3)):
            bank = [cs for cs, v in rows.items() if signal(v, t)[0] == 0]
            zeros[str(t)] = {"count": len(bank), "example": bank[:1]}
        # A rational square (1-2t)^2 = -(153+204v)/153 must
        # have denominator dividing 9 in reduced form.
        for n in range(5):
            t = Q(3 - n, 6)
            hit = sum(v * 204 == -153 - 17 * n * n for v in rows.values())
            assert hit == zeros[str(t)]["count"]
            if n < 3:
                assert hit == 0
        low, high = min(rows.values()), max(rows.values())
        assert low * 204 >= -445
        if other is None:
            assert rows[(1234, 1240, 1592)] == Q(-53, 68)
            assert -1 - 4 * rows[(1234, 1240, 1592)] / 3 == Q(2, 51)
        # Every exterior seat has level -29. Coefficients multiply
        # choose(number of exterior seats,k), with fixed A and auxiliary.
        need = set().union(*(g[i] for i in ds)) - set(ds) - {B}
        free = sorted(set(g) - set(ds) - need - {B})
        left = 3 * len(ds) - len(need)
        assert sum(levels[i] == -29 for i in free) >= left
        coeff = []
        for k in range(left + 1):
            coeff.append(
                sum(
                    sum(levels[i] for i in need | set(s))
                    - 29 * k
                    - 3 * sum(levels[i] for i in ds)
                    == -306
                    for s in combinations(free, left - k)
                )
            )
        assert (
            coeff[0] == len(centered)
            and coeff[1] == int(other == 1240)
            and not any(coeff[2:])
        )
        out[str(other or "none")] = dict(
            exterior_binomial_coefficients=coeff,
            doubles=ds,
            eligible=len(rows),
            voltage_range=[str(low), str(high)],
            centered=centered,
            zero_mean=zeros,
        )
    assert [len(y["centered"]) for y in out.values()] == [0, 5, 2]
    table = {}
    for t in (Q(0), Q(1, 4), Q(1, 2), Q(1, 6), Q(1, 3), Q(-1, 6), Q(-1, 3)):
        p, m, z = signal(-Q(3, 2), t)
        assert p == t * (t - 1) / 4 and m == -Q(1, 6) and p == (9 * z / 2 - Q(1, 4)) / 2
        table[str(t)] = list(map(str, (p, m, z)))
    return dict(
        release=report["release"],
        run=report["run"],
        manifest_sha256=PIN,
        sample_sha256=report["sample_sha256"],
        offset=OFFSET,
        opening=[A, B],
        receiver=[1243, 1240],
        levels_204=levels,
        layouts=out,
        mean_work_mean_signal_second_moment=table,
    )


if __name__ == "__main__":
    print(json.dumps(run("--archive" in sys.argv), indent=2))
