"""Inverse-range work tested with logarithms of neutral arrival transforms."""

from fractions import Fraction as F
from itertools import pairwise
import json

from flint import arb, arb_mat, ctx
from sympy import Poly, S, Symbol, cancel, diff, fraction

from . import concave

X = Symbol("x")


def certify(expr):
    """Sign on x>0 by polynomial coefficients. Return greatest degree first."""
    num, den = (Poly(v, X) for v in fraction(cancel(expr)))
    assert num.domain.is_ZZ and den.domain.is_ZZ
    assert all(c >= 0 for c in den.all_coeffs()) and den.eval(0) > 0
    assert num.eval(1) > 0 and all(c >= 0 for c in num.all_coeffs())
    return list(map(int, num.all_coeffs()))


def example(H, work):
    """Calibrate on the first pair. The offset control also uses the second."""
    ranges = []
    for p in H[1:]:
        ranges.append((arb(p.denominator) / p.numerator).log())
    costs = [arb(w.numerator) / w.denominator for w in work]

    def forecast(offset):
        inv = [1 / (r + offset) for r in ranges]
        delta = [x - y for x, y in pairwise(inv)]
        return [costs[0] * v / delta[0] for v in delta]

    predicted = forecast(0)
    ratio = costs[1] / predicted[1]
    assert arb("1.73987") < ratio < arb("1.73988")
    a, b, c = ranges[:3]
    k = costs[1] / costs[0] * (b - a) / (c - b)
    offset = (k * c - a) / (1 - k)
    assert offset > 0
    adjusted = forecast(offset)
    assert abs(adjusted[1] - costs[1]) < arb("1e-35")
    assert adjusted[2] > costs[2] + arb(".003")
    return dict(
        arrival=list(map(str, H)),
        predicted=list(map(float, predicted)),
        strength_ratio=float(ratio),
        offset=float(offset),
        adjusted=list(map(float, adjusted)),
    )


def offset_witness(y, work):
    """A fitted offset and four positive weights interpolate all four intervals."""
    discounts = (F(1, 1000), F(1, 100), F(3, 200), F(100))
    targets = [F(60, n) for n in (808, 800, 795, 793, 792)]
    assert [1 / a - 1 / b for a, b in pairwise(targets)] == work
    rows = [[arb(1)] for _ in targets]
    for discount in discounts:
        x = S(discount.numerator) / discount.denominator
        inverse = F(1)
        for row, z in zip(rows, y[1:6], strict=True):
            inverse *= F(1 + z.subs(X, x))
            row.append((arb(inverse.numerator) / inverse.denominator).log())
    matrix = arb_mat(rows)
    target = arb_mat([[arb(t.numerator) / t.denominator] for t in targets])
    det = matrix.det()
    assert det > 0
    solution = matrix.solve(target)
    assert all(solution[i, 0] > 0 for i in range(5))
    values = matrix * solution
    for i, cost in enumerate(work):
        observed = 1 / values[i, 0] - 1 / values[i + 1, 0]
        residual = observed - arb(cost.numerator) / cost.denominator
        assert residual.contains(0) and abs(residual) < arb("1e-30")
    return dict(
        discounts=list(map(str, discounts)),
        ranges=list(map(str, targets)),
        determinant=float(det),
        offset=float(solution[0, 0]),
        weights=[float(solution[i, 0]) for i in range(1, 5)],
    )


def verify():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    data = concave.verify()
    a, b = data["inward"], data["outward"]
    work = list(map(F, data["work"]))
    assert work[1] / work[0] == F(5, 8)
    # y_i = H_(i-1)/H_i - 1. The last shell has no outward neighbour.
    y = [S.Zero] * 7
    for i in range(5, 0, -1):
        y[i] = cancel((X + b[i] * y[i + 1] / (1 + y[i + 1])) / a[i])
    u, v, w = y[1:4]
    order = [certify(u - v), certify(v - w)]
    simple = certify(19 * (v + w) - 13 * u)
    assert simple[-2:] == [0, 0]
    # Derivative of 25 log U_2 - 17 log U_3 - 6 log U_1.
    derivative = sum(n * diff(z, X) / (1 + z) for n, z in ((25, v), (-17, w), (-6, u)))
    assert all(z.subs(X, 0) == 0 for z in (u, v, w))
    positive = certify(derivative)
    assert len(positive) == 14 and min(positive) > 0
    quad = Poly(85 * X * (1 + X) - (12 - 5 * X) * (25 * X - 6), X)
    assert quad.LC() > 0 and quad.discriminant() == -455
    simple_bound = F(32, 19) * work[1] / work[0]
    bound = F(12, 5) * work[1] / work[0]
    assert bound > simple_bound > 1

    H = [F(1)]
    for z in y[1:6]:
        H.append(H[-1] / F(1 + z.subs(X, 1)))
    assert H[1:] == [1 - F(x) for x in data["discount"]["ranges"]]
    with ctx.workprec(160):
        test = example(H, work)
        fitted = offset_witness(y, work)
    return dict(
        simple_bound=str(simple_bound),
        lower_bound=str(bound),
        held_upper=str(work[1] / bound),
        order=order,
        simple=simple,
        derivative=positive,
        unit_discount=test,
        offset_witness=fitted,
    )


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
