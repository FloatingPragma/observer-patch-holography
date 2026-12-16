"""All orders in the field price on the shortest depth and lateral periods."""

from itertools import product
from math import prod

from flint import arb, arb_mat, ctx

from .. import box

SHAPES = ((1, 1, 2), (2, 1, 2), (2, 2, 2))


def positions(shape, c):
    n = prod(shape)
    sites = range(n)
    # Position differences are bitwise sums for periods one and two.
    x, y = (n//2 if shape[0] == 2 else 0), (2 if shape[1] == 2 else 0)
    w = [arb(0) for _ in sites]
    for step, rate in ((x, arb(1)/3), (y, arb(1)/3), (x ^ y, arb(1)/3), (1, c)):
        w[0] += rate
        w[step] -= rate

    def character(k, step):
        return (-1)**(k & step).bit_count()

    g = [arb(0) for _ in sites]
    for k in range(1, n):
        a = 5-2*character(k, 1)
        b = 1+character(k, x)+character(k, y)
        coefficient = arb(a)/(a*a-b*b)
        if not coefficient <= arb(3)/8:
            raise ArithmeticError("Check electric norm")
        for j in sites:
            g[j] += coefficient*character(k, j)/n
    return w, g


def predict(shape, divisor=1):
    if shape not in SHAPES or divisor not in (1, 16, 32):
        raise ValueError("Check the shape and price range")
    with ctx.workprec(192):
        c = (arb(2)/3).sqrt()
        price = arb(9)/(box.PHASE_DENOMINATOR*divisor)
        w, g = positions(shape, c)
        n = len(w)
        rest = price*g[0]
        # Free complement costs at least 4/3. Separate the charged doublet.
        margin = arb(4)/3-rest*3/2
        if not (rest > 0 and margin > 4*n*price*3/8):
            raise ArithmeticError("Check the next shell")

        pair = arb_mat([[2*w[i ^ j]+(2*price*(g[0]-g[i]) if i == j else 0)
                         for j in range(n)] for i in range(n)])
        neutral = -4*c**2*n*pair.inv()[1, 1]
        sites = list(product(range(n), repeat=2))

        def entry(r, s, u, v):
            left, right = r ^ u, s ^ v
            value = arb(0)
            if right == 0:
                value += w[left]
            if left == 0:
                value += w[right]
            if left == right:
                value += w[left]
            if left == right == 0:
                value += 2*price*(g[0]+g[r ^ s]-g[r]-g[s])
            return value

        triple = arb_mat([[entry(r, s, u, v) for u, v in sites] for r, s in sites])
        # Columns give opposite spin and the unnormalised same-spin difference.
        drive = arb_mat([[int(s == 1), int(s == 1)-int(r == 1)] for r, s in sites])
        response = drive.transpose()*triple.inv()*drive
        charged = c-2*c**2*(response[0, 0]+response[1, 1]/2)
        value = rest*(charged-neutral)
        if not value.is_finite():
            raise ArithmeticError("Unresolved inverse")
        return dict(rest=rest, neutral=neutral, charged=charged, product=value,
                    coefficient=(value-c**2)/price)


if __name__ == "__main__":
    for dims in SHAPES:
        for scale in (1, 16, 32):
            print(dims, scale, predict(dims, scale))
