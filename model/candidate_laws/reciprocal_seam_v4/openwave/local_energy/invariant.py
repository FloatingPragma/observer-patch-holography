"""Exact rank test for a charge write and a single electric receiver.

Use the deposited Level 1 incidence directly. All updates, differences and
determinants are reductions of rational operations modulo a prime.
"""

from fractions import Fraction

from ....reciprocal_seam.openwave.row_29.forced_step import forced_step as source
from ...research.free_records.box import cli
from ...source import check_chart

HOME = (0, 3)
ACTIVE = (10, 11)
BRIDGE = (0, 16)
PRIME = 1_000_033
DIM = 52


def chart():
    return source.sphere_chart(
        f"level1-seed{source.SEED}", "registered", *source.archive(1)
    )


def reduce_fraction(x, prime):
    return x.numerator * pow(x.denominator, -1, prime) % prime


def responses(c, launch, prime, counts=2 * DIM - 1):
    """Successive signed differences after a held +3 write, one trace per seam."""
    h = pow(3, -1, prime)
    scale = [reduce_fraction(Fraction(1, 3) / a, prime) for a in c.areas]
    electric = [3 * int(edge == launch) for edge in c.seams]
    flux = [0] * c.faces
    traces = [[] for _ in c.seams]
    for _ in range(counts):
        # Phi' = Phi - h C^T E. Both sides of a bridge cancel.
        for e, sides in zip(electric, c.sides, strict=True):
            for f, sign in sides:
                flux[f] -= sign * h * e
        flux = [x % prime for x in flux]
        # E' - E = h C A^-1 Phi'.
        for i, sides in enumerate(c.sides):
            delta = sum(s * scale[f] * flux[f] for f, s in sides) % prime
            traces[i].append(delta)
            electric[i] = (electric[i] + delta) % prime
    return traces


def hankel_det(trace, prime):
    """det(trace[i+j]) with row pivoting over the prime field."""
    n = (len(trace) + 1) // 2
    assert len(trace) == 2 * n - 1
    a = [trace[i : i + n] for i in range(n)]
    det = 1
    for i in range(n):
        j = next((j for j in range(i, n) if a[j][i]), None)
        if j is None:
            return 0
        if j != i:
            a[i], a[j] = a[j], a[i]
            det = -det
        det = det * a[i][i] % prime
        inverse = pow(a[i][i], -1, prime)
        for row in a[i + 1 :]:
            multiplier = row[i] * inverse % prime
            for k in range(i + 1, n):
                row[k] = (row[k] - multiplier * a[i][k]) % prime
    return det


def read(mounted=False):
    info = check_chart(mounted)
    c = chart()
    assert c.faces == 27 and len(c.seams) == 105
    assert all(len(s) == 2 and s[0][1] == -s[1][1] for s in c.sides)
    assert DIM == 2 * (c.faces - 1)
    # Bound ||K||_infinity directly from the absolute incidences.
    rim = [0] * c.faces
    for sides in c.sides:
        (i, _), (j, _) = sides
        if i != j:
            rim[i] += 1
            rim[j] += 1
    bound = max(
        sum(Fraction(rim[f], 9) / c.areas[f] for f, _ in sides)
        for sides in c.sides
        if sides[0][0] != sides[1][0]
    )
    assert bound == Fraction(4, 3)
    # Reciprocity exchanges launch and receiver in the electric response.
    traces = responses(c, HOME, PRIME)
    direct = responses(c, ACTIVE, PRIME)[c.index[HOME]]
    assert direct == traces[c.index[ACTIVE]]
    assert direct[0] == reduce_fraction(Fraction(-2, 29), PRIME)
    assert not any(responses(c, BRIDGE, PRIME)[c.index[HOME]])
    dets = [hankel_det(t, PRIME) for t in traces]
    zeros = [i for i, det in enumerate(dets) if not det]
    assert all(not any(traces[i]) for i in zeros)
    assert zeros == [i for i in range(len(c.seams)) if c.bridge(i)]
    return dict(
        level1=info,
        receiver=list(HOME),
        charge_write=3,
        prime=PRIME,
        dimension=DIM,
        spectral_upper_bound=str(bound),
        counts=len(direct),
        active=list(ACTIVE),
        first_difference="-2/29",
        active_determinant=dets[c.index[ACTIVE]],
        full_rank=len(dets) - len(zeros),
        bridges=[list(c.seams[i]) for i in zeros],
        determinants={f"{a}-{b}": d for (a, b), d in zip(c.seams, dets, strict=True)},
    )


if __name__ == "__main__":
    cli(read, __file__)
