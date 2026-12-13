"""Two active contacts in a single time-independent field action."""

from fractions import Fraction as Q

import sympy as sp

from ...research.free_records.box import cli
from ...source import check_chart
from . import invariant

TIPS = ((10, 11), (10, 13))
READERS = ((6, 20), (34, 73))


def advance(chart, column):
    nxt = [Q()] * len(column)
    for face, area in zip(chart.curl, chart.areas, strict=True):
        curl = sum(column[i] * sign for i, sign in face.items()) / (9 * area)
        for i, sign in face.items():
            nxt[i] += sign * curl
    return nxt


def positive(chart):
    # Prove 9 A - Cᵀ C positive by symmetric elimination on the 27 faces.
    c = sp.Matrix(
        [[face.get(i, 0) for face in chart.curl] for i in range(len(chart.seams))]
    )
    m = 9 * sp.diag(*map(sp.Rational, chart.areas)) - c.T * c
    pivots = []
    while m.rows:
        assert m[0, 0] > 0
        pivots.append(str(m[0, 0]))
        m = m[1:, 1:] - m[1:, 0] * m[0, 1:] / m[0, 0]
    return pivots


def margin():
    # Bound the norm of the difference from the freely rotating reference.
    # V_i <= (15/2 sqrt(43) + 45/4)/108 < 9/16 on this preparation.
    assert (108 * Q(9, 16) - Q(45, 4)) ** 2 > Q(15, 2) ** 2 * 43
    low, high = Q(785, 1000), Q(786, 1000)
    assert 2 * (Q(9, 16) * high**2) ** 2 < Q(1, 2) ** 2
    assert (Q(9, 16) * high) ** 2 < 2 * Q(8, 25) ** 2
    # The reference amplitude is 2/3 sin(3g/2). The sine is increasing here.
    x = 3 * low / 2
    amp = Q(2, 3) * (x - x**3 / 6) - Q(8, 25)
    assert amp > 0 and amp**2 > Q(8, 100)
    # Exact c2(1-t) moments. |j_i-j0| <= t²/2 on 0..1.
    t = sp.Symbol("t")
    s = 1 - t
    c2 = s * (1 + s) * (1 - s) * (2 + s) / 24
    moments = [Q(sp.integrate(c2 * t**i, (t, 0, 1))) for i in range(4)]
    base = 2 * low**2 * moments[1] - 3 * high**4 * moments[3]
    signal = 3 * (Q(148, 10000) * base - Q(223, 10000) * moments[2] / 2)
    one = 3 * Q(8, 10000) * high * moments[0]
    assert signal > Q(217, 1000000)
    assert one < Q(5, 100000)
    return dict(
        tip_probability_floor=float(amp**2),
        moments=list(map(str, moments)),
        reference_integral=str(base),
        two_arm_lower=str(signal),
        two_arm_floor=float(signal),
        missing_arm_absolute_upper=str(one),
        missing_arm_ceiling=float(one),
    )


def read(mounted=False):
    info = check_chart(mounted)
    c = invariant.chart()
    powers = []
    for edge in TIPS:
        col = [Q(e == edge) for e in c.seams]
        bank = []
        for _ in range(12):
            col = advance(c, col)
            bank.append([col[c.index[pair]] for pair in READERS])
        powers.append(bank)
    tail = Q(1, 4) ** 11 * Q(4, 3)
    readings = []
    for i, edge in enumerate(READERS):
        kernels = []
        for j, source in enumerate(TIPS):
            z = [v[i] for v in powers[j]]
            assert z[0] == 0
            assert z[1] == (-Q(2, 135) if i == j else 0)
            lo = -z[1] - sum(max(a, 0) / 4**n for n, a in enumerate(z[2:], 1)) - tail
            hi = -z[1] - sum(min(a, 0) / 4**n for n, a in enumerate(z[2:], 1)) + tail
            if i != j:
                assert max(abs(lo), abs(hi)) < Q(8, 10000)
            kernels.append(
                dict(
                    source=list(source),
                    powers=list(map(str, z)),
                    low=str(lo),
                    high=str(hi),
                )
            )
        lower = sum(Q(k["low"]) for k in kernels)
        upper = sum(max(abs(Q(k["low"])), abs(Q(k["high"]))) for k in kernels)
        assert lower > Q(148, 10000) and upper < Q(223, 10000)
        readings.append(
            dict(
                receiver=list(edge),
                kernels=kernels,
                sum_lower=float(lower),
                sum_of_absolute_upper=float(upper),
            )
        )
    return dict(
        manifest=info["manifest_sha256"],
        positive_pivots=positive(c),
        checks=margin(),
        readings=readings,
    )


if __name__ == "__main__":
    cli(read, __file__)
