"""Enclose probabilities and gradients over every ordered split of one clock turn."""

from itertools import product
import json

from flint import acb, acb_mat, arb, ctx

from ..source_release.angle_bound import direction, generator, IM
from . import receipt

BITS, DEPTH = 144, 5


def polynomial(openings, delivery_turns=46):
    """Amplitude coefficients for exp(-i pi (m a + n b)/6), m,n in {-1,0,1}."""
    phi = (1 + arb(5).sqrt()) / 2
    axis = direction(1, phi)
    axis_proj = acb_mat([[x * y for y in axis] for x in axis])
    orthogonal = (
        acb_mat([[int(i == j) for j in range(3)] for i in range(3)]) - axis_proj
    )
    proj = [axis_proj, orthogonal]

    def exact(z):
        n, d = z.as_integer_ratio()
        return arb(n) / d

    first, middle, last = [
        (generator(port) * (IM * (exact(lo) - exact(hi)) / (2 * arb(3).sqrt()))).exp()
        for port, (lo, hi) in zip((0, 1, 5), openings, strict=True)
    ]

    def block(matrix):
        return acb_mat([[matrix[i, j] for j in range(3)] for i in range(3)])

    # All free turns on the doublet are scalar. On the triplet, the
    # middle pulse and a free turn commute, so combine the two gaps.
    total = -IM * arb.pi() * (1 + delivery_turns) / 6
    d = (last * middle * first)[3, 3] * (total * (phi + 1)).exp() / 2
    coeff = {(0, 0): d}
    for f, k, h in product(range(2), repeat=3):
        A = proj[f] * block(last * middle) * proj[k] * block(first) * proj[h]
        key = h - k, k - f
        coeff[key] = coeff.get(key, acb(0)) + A[0, 0] * (total * f).exp() / 2
    return coeff


def value(coeff, a, b):
    u = -IM * arb.pi() / 6
    amp, da, db = acb(0), acb(0), acb(0)
    for (m, n), c in coeff.items():
        term = c * (u * (m * a + n * b)).exp()
        amp += term
        da += term * m
        db += term * n
    s = 2 * amp.conjugate() * u
    return abs(amp) ** 2, (s * da).real, (s * db).real


def grid(depth=DEPTH):
    bins = [arb((2 * i + 1, -depth - 1), (1, -depth - 1)) for i in range(2**depth)]
    for j, b in enumerate(bins):
        for i, a in enumerate(bins[: j + 1]):
            yield a, b, i == j


def report():
    openings, frozen = receipt.read()
    with ctx.workprec(BITS):
        c = polynomial(openings)
        steps = []
        tail = []
        for a, b, diagonal in grid():
            _, da, db = value(c, a, b)
            steps.append(-da)
            if diagonal:
                tail.append(-(da + db))

        def enclose(numbers):
            return [
                min(int((z * 10000).lower().floor().unique_fmpz()) for z in numbers),
                max(int((z * 10000).upper().ceil().unique_fmpz()) for z in numbers),
            ]

        free, after = enclose(steps), enclose(tail)
        if min(free[0], after[0]) < 200:
            raise ArithmeticError("lost a gradient bound")
        nominal = value(c, 1, 1)[0]
        if not abs(nominal - frozen) < arb(1) / 10**11:
            raise ArithmeticError("prior forecast differs")
        # A change of rate on the same 46 delivery writes can offset
        # three equal contact intervals exactly by continuity.
        changes = {}
        for ms, sign in ((65, 1), (66, -1)):
            other = polynomial(openings, 46 + arb(ms) / 1000)
            difference = value(other, arb(1) / 3, 1)[0] - nominal
            if not difference * sign > 0:
                raise ArithmeticError("failed to bracket equal probability")
            changes[str(ms)] = enclose([difference])
        return dict(
            compensated_thirds_minus_native_1e4=changes,
            measurement=receipt.archive.digest(receipt.FILE),
            precision=BITS,
            bins=2**DEPTH,
            boxes=len(steps),
            negative_first_partial_1e4=free,
            negative_diagonal_derivative_1e4=after,
            positive_1e4={
                "native": enclose([nominal]),
                "thirds": enclose([value(c, arb(1) / 3, 1)[0]]),
                "all_before_free": enclose([value(c, 0, 0)[0]]),
            },
        )


if __name__ == "__main__":
    print(json.dumps(report(), indent=1, allow_nan=False))
