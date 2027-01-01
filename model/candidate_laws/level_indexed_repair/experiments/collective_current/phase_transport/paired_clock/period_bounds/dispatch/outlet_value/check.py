"""Test additive prices against six paid job bills under two grant orders."""

from fractions import Fraction as F
from itertools import product
from pathlib import Path
from runpy import run_path

BILLS = (Path(__file__).resolve().parents[6] / "particle_identification/joint"
         / "field_probe_x/reversible_command/continuation/lattice/same_clock/peer/bills")
W = (2, 2, 1, 1, 1, 1)
Z = (1, 1, 1, 1, 1, 2)
SPLIT = (3, 1, 3, 1, 2, 2)
LIMIT = (57, 5, 49, 9, 29, 31)


def workers(q):
    """Solve the four complete-turn balances with six separately valued outlets."""
    n = F(sum(q), 6)
    return (n,) + tuple((n + a + b) / 3 for a, b in zip(q[::2], q[1::2]))


def det(m):
    (a, b, c), (d, e, f), (g, h, i) = m
    return a*(e*i-f*h) - b*(d*i-f*g) + c*(d*h-e*g)


def forms(h):
    """Nine times the total and between-row centred sums of squares."""
    indices = range(len(h[0]))
    sums = [tuple(map(sum, zip(*h[k:k+3]))) for k in (0, 3, 6)]
    total = tuple(map(sum, zip(*sums)))

    def gram(a, scale):
        return [[scale*sum(r[i]*r[j] for r in a) - total[i]*total[j]
                 for j in indices] for i in indices]

    return gram(h, 9), gram(sums, 3)


def pencil(rows, grouped):
    h = [tuple(a-b for a, b in zip(v[::2], v[1::2])) for v in rows]
    # General paired prices, deviations in (w,p,z,a,b) order.
    ext = [r + (sum(v[:2])-sum(v[4:]), sum(v[2:4])-sum(v[4:]))
           for r, v in zip(h, rows, strict=True)]
    if not grouped:
        assert ext == [
            (0, 1, -1, 1, 0), (0, -1, 1, 1, 0), (0, 1, 1, 1, 0),
            (1, 0, 1, 0, 1), (-1, 0, 1, 0, 1), (1, 0, -1, 0, 1),
            (0, 1, -1, 1, 0), (0, 0, 0, 2, 2), (0, 0, 0, 2, 2)]
    else:
        # Restrict grouped forms to PNNW's fast test w=p+3(a-b), z=a+2b.
        e, f = forms([(w+p, 3*w+z+a, -3*w+2*z+b) for w, p, z, a, b in ext])
        assert e == [[74, 76, -172], [76, 440, -308], [-172, -308, 896]]
        assert f == [[2, -8, -16], [-8, 32, 64], [-16, 64, 128]]
        # These 27 points determine every coefficient of the quadratic identities.
        for p, a, b in product((-1, 0, 1), repeat=3):
            v = (p, a, b)
            u, s = [sum(v[i]*v[j]*r[i][j] for i, j in product(range(3), repeat=2))
                    for r in (e, f)]
            assert 23*(2*u-5*s) == 6*((23*p+32*a-44*b)**2 + 8*(217*a*a-545*a*b+310*b*b))
            if not b:
                assert u-6*s == 62*(p+2*a)**2
            if a+b == 0:
                assert u-36*s == 2*(p-20*a)**2

    # Stronger requirement: the four grant prices agree separately.
    e, f = forms(h)
    assert e[0][0] > 0 and e[0][0]*e[1][1] > e[0][1]**2 and det(e) > 0
    # Equality at four distinct integers proves the cubic identity.
    for t in range(4):
        poly = (21*t-1)**2 if grouped else 171*t*t-50*t+3
        assert det([[t*a-b for a, b in zip(u, v)] for u, v in zip(e, f)]) == 216*t*poly
    direction = (1, 1, 1) if grouped else (1, 1, 0)
    assert all(sum(a*b for a, b in zip(v, direction)) == 0 for v in f)


def moments(bills, q):
    values = [sum(a*b for a, b in zip(row, q, strict=True)) for row in bills]
    assert len(values) == 2306
    mean = F(sum(values[:2304]), 2304)
    y = [v*mean.denominator - mean.numerator for v in values]
    products = [sum(y[i]*y[i+k] for i in range(2304)) for k in range(3)]
    assert products[0] > 0
    return tuple(F(v, products[0]) for v in products[1:])


def check():
    audit = run_path(str(BILLS / "read.py"))
    verified = audit["check"]()  # Both sides of each payment and N's 19-credit intervals.
    m = audit["M"]
    data = audit["read"](BILLS / "jobs.json.gz", audit["DIGEST"])
    assert workers(SPLIT) == (2,)*4
    assert workers(LIMIT) == (30, F(92, 3), F(88, 3), 30)
    assert workers(W) == (F(4, 3), F(16, 9), F(10, 9), F(10, 9))
    assert workers(Z) == (F(7, 6), F(19, 18), F(19, 18), F(25, 18))
    fast = F(1, 16), F(1, 256)
    total = 0
    for i, order in enumerate(m["ORDERS"]):
        rows = [m["vector"](x, order[:4]) for x in product(range(3), repeat=2)]
        pencil(rows, i)
        for mount in ("5/1", "6/-1"):
            readings, _ = verified[mount, order]
            requests = bytes.fromhex(data[mount][order]["requested"])
            bills, _ = audit["measured"](requests)
            assert set(rows) == set(bills) and all(sum(row) == 4 for row in bills)
            assert moments(bills, W) == readings[0][1][1:] == (F(7, 16), F(49, 256))
            assert moments(bills, Z) == readings[1][1][1:] == (fast, (F(17, 80), F(101, 1280)))[i]
            assert moments(bills, SPLIT) == (fast, (F(43, 592), F(85, 9472)))[i]
            assert moments(bills, LIMIT) == (fast, (F(7, 96), F(7, 768)))[i]
            total += len(bills)
    return total


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print(check(), "six-buyer inquiries checked")
