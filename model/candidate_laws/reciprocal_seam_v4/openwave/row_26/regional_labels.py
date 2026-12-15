"""Feasibility and obstruction using only the ordered triple's four distinct scores."""

from functools import lru_cache
from flint import acb_mat, arb, ctx

from . import regional_scale as rs

LOW = "1.220591"
HIGH = "1.220592"
# Coefficients of C, D, alternating probability and the normalization in rs.UNIT.
NEAR = (4524358518, 10000000000, -27227246970, 27031957)
FAR = (4630000000, 10000000000, -13890000000, 0)


def steady_test(coefficients):
    c, d, a, b = coefficients
    assert d == rs.UNIT
    return rs.positive((c, c, c, d, a, b))


def labels(column):
    return [sum(column[:3]), *column[3:]]


MODES = (("000012", -17431), ("000001", 46825), ("001122", 200000))


@lru_cache(maxsize=1)
def columns():
    """Four fixed columns including the uniform reference, at 1024 bits."""
    with ctx.workprec(1024):
        entries = []
        for word, centre in MODES:
            eye, h, obs = rs.ref.support(tuple(map(int, word)))
            if centre == 200000:
                # Reduce the exact eigenvalue 2 to the helper's checked root 1.
                h, centre = h - eye, 100000
            (v,) = rs.ref.traces(eye, h, obs[:6], (centre,), rounds=630)
            entries.append(v)
        entries.append([arb(1) / 3] * 3 + [arb(0), arb(1) / 27, arb(1)])
        return entries


def solve(beta):
    """Stationary weights and the independently predicted signs at beta."""
    entries = columns()
    a = acb_mat([labels(v) for v in entries]).transpose()
    assert abs(a.det()) > arb("1e-6")
    weights = a.solve(acb_mat([[v] for v in labels(rs.target(beta))]))
    signs = acb_mat([v[:3] for v in entries]).transpose() * weights
    return weights, signs


def combination():
    """Select stationary modes before B. Match the four labels at LOW."""
    with ctx.workprec(1024):
        weights, signs = solve(arb(LOW))
        assert all(
            z.imag.contains(0) and z.real > arb("1e-7") and z.real.rad() < arb("1e-20")
            for z in weights.entries()
        )
        assert (signs[2, 0] - signs[0, 0]).real > arb(".13")
        return [float(z.real) for z in weights.entries()]


def exclusion():
    """Above HIGH either the first or second steady comparison fails."""
    with ctx.workprec(160):
        hi, cut = arb(HIGH), arb("1.28")
        k = arb(3).sqrt() / 2
        c, d, a, b = (arb(x) / rs.UNIT for x in NEAR)
        assert d == 1
        gap = sum(
            x * z for x, z in zip((c, d, a, b), labels(rs.target(hi)), strict=True)
        )
        assert gap < arb("-1e-8")
        # Multiply the comparison by Z/u. Bound the derivative to the cut.
        h = 3 * c + a + b
        assert h < 0
        upper = (
            k * (24 * c + 16 * b) * (k * cut).sinh()
            - 16 * k**2 * (k * hi).cosh()
            - 3 * h * (-3 * hi / 2).exp() / 2
            + 15 * b * (3 * cut / 2).exp()
        )
        assert upper < -5
        # On the tail divide the second comparison by the mixed frequency.
        assert FAR[1] == rs.UNIT and FAR[2] == -3 * FAR[0] and FAR[3] == 0
        assert arb(3 * FAR[0]) / (2 * rs.UNIT) - k * (k * cut).tanh() < arb("-.0013")


if __name__ == "__main__":
    print("Feasible weights at", LOW, combination())
    for coeff in (NEAR, FAR):
        print("Positive integer check", steady_test(coeff))
    exclusion()
    print("Excluded from", HIGH)
