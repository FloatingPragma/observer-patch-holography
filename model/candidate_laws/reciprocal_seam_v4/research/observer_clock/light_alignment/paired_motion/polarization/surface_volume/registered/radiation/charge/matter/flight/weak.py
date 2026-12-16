"""First change of the product of resting energy and drive curvature."""

from itertools import product
from math import prod

from flint import arb, ctx
from scipy import sparse

from .. import box, plane, ring
from . import flux


def slope(shape):
    """Fixed volume, right derivative in kappa. No use of response measurements."""
    n = prod(shape)
    with ctx.workprec(160):
        c = (arb(2)/3).sqrt()
        mass = spread = pair = arb(0)
        for address in product(*map(range, shape)):
            if not any(address):
                continue
            b, e, green = box.symbol(address, shape)
            x, y, z = (2*arb.pi()*j/k for j, k in zip(address, shape, strict=True))
            r = (3-x.cos()-y.cos()-(x-y).cos())/3
            horizontal = e**2*(b[0]*b[0]+b[1]*b[1])+r*r
            g = green/n
            mass += g*b[3]
            spread += c*g*(r/e+c*(1+z.cos())*horizontal/e**3)
            pair += g**2*b[3]**2/e
        loss = c**2*pair/mass
        if not (loss > 0 and spread.is_finite()):
            raise ArithmeticError("Unresolved response coefficient")
        return dict(linear=mass, lateral=spread, virtual=loss, coefficient=spread-loss)


def ring_check(n, divisor):
    """Independent reduced-price test using the full spin blocks."""
    kappa = plane.KAPPA/divisor
    energy, curvature = [], []
    for q in (0, 1):
        k, costs = ring.components(n, (n+q, n), 1)
        h = k+sparse.diags(kappa*costs)
        e, vectors = ring.diagonalize(k, costs, kappa, 2)
        energy.append(e[0])
        curvature.append(flux.response(h, flux.links(n, q), e[0], vectors[:, 0]))
    return ((energy[1]-energy[0])*(curvature[1]-curvature[0])-2/3)/kappa


if __name__ == "__main__":
    for dims in ((1, 1, 2), (2, 1, 2), (2, 2, 2), (1, 1, 3), (1, 1, 4),
                 (3, 3, 3), (4, 4, 4), (5, 5, 5), (8, 8, 8), (16, 16, 16)):
        print(dims, slope(dims))
    for length in (4, 3):
        print(length, [ring_check(length, scale) for scale in (16, 32)])
