"""Interval certificates for distinguishable readings at arbitrary dates."""

from fractions import Fraction


# Endpoints are multiples of 1/64 in the half-difference of the two gaps.
# Coefficients in thousandths, grouped by the three functions in SPEED.md.
TRIPLES = (
    (0, 4, (879, 1001, 148, -38, -816, -489)),
    (4, 7, (905, 1087, 134, 22, -809, -413)),
    (7, 10, (888, 946, 135, 25, -694, -119)),
    (10, 13, (879, 849, 162, 35, -627, 209)),
    (13, 16, (886, 760, 185, -10, -353, 605)),
)
FOUR = ((413, 781), (113, 266), (169, -38), (245, 59), (115, 29))


def unequal_three():
    """Two unequal gaps taking one unit of time in total."""
    from flint import arb

    pi = arb.pi()
    reached = 0
    for lo, hi, data in TRIPLES:
        assert reached == lo < hi
        reached = hi
        a, b, c, d, e, f = (arb(k)/1000 for k in data)
        first = (a*a+b*b).sqrt()
        second = (c*c+d*d).sqrt()
        last = (e*e+f*f).sqrt()
        assert first < 1.5 and second < 0.25 and last < 1

        # Tail. Freeze u and bound the vector norm at x=8. Beyond 8 it
        # can grow by at most last per unit. For |u|>=4 use |sinc u|<=1/4.
        for j in range(65):
            u = arb(j)/16
            co = u.cos()
            si = u.sin()/u if j else arb(1)
            norm = ((a*co+8*e*si)**2+(b*co+8*f*si)**2).sqrt()
            assert 8 - norm - (first+4*last)/32 - second > 1

        # Linear interpolation in x and then in the gap parameter.
        xx = (3*pi/2)**2*(first+8*last) + 3*pi*last + (2*pi)**2*second
        dd = (16*pi)**2*(first+8*last/3)
        margin = 1 + (xx/64**2 + dd/512**2)/8
        for i in range(513):
            x = arb(i)/64
            t = pi*x
            p = a*t.cos()+b*t.sin()
            q = e*t.cos()+f*t.sin()
            base = x+c*(2*t).cos()+d*(2*t).sin()
            for j in range(8*lo, 8*hi+1):
                u = 2*t*j/512
                si = u.sin()/u if i*j else arb(1)
                assert base+p*u.cos()+q*x*si > margin
    assert reached == 16


def middle_gap():
    """Exclude the short-long-short exception for six readings."""
    from flint import arb

    size = sum(abs(a)+abs(b) for a, b in FOUR)
    assert size == 2228
    # Second derivative bound in each variable times squared mesh / 8.
    bound = 40*size*Fraction(1, 8000)
    error = bound*(Fraction(8, 192)**2 + Fraction(4, 96)**2 + Fraction(3, 128)**2)
    margin = 1000*(1+arb(error.numerator)/error.denominator)
    for i in range(257):
        x = arb(i)/64
        t = 2*arb.pi()*x
        for j in range(9):
            a = arb(64+j)/192
            for k in range(13):
                b = arb(60+k)/96
                value = 1000*x
                for s, (p, q) in zip((a, 2*a, b, a+b, 2*a+b), FOUR, strict=True):
                    value += p*(t*s).cos()+q*(t*s).sin()
                assert value > margin


def imperfect_five():
    """Check the five-date error allowance in SPEED.md."""
    from flint import arb

    pi = arb.pi()
    lengths = (326, 158, 89, 41)
    for n, bounds in ((2, (300,)), (5, lengths)):
        for k, limit in enumerate(bounds, 1):
            a = arb(k-n)/n**2
            angle = pi*k/n
            b = a*angle.cos()/angle.sin() - 1/(pi*n)
            assert a*a + b*b < (arb(limit)/1000)**2

    rho = (arb(4)/160000).sqrt()
    target = arb(7)/5
    single = arb(1)/4 - 3*rho/10
    assert 6*single > target
    assert 1 - rho*(arb(7)/4 + 50/pi) + 2*single > target

    # If T <= target, insert this upper limit on the right as well.
    assert sum(lengths) == 614
    weighted = sum(k*w for k, w in zip(lengths, (1, 2, 3, 0), strict=True))
    assert arb(2)/5 - (614*rho + pi*target*weighted/96)/1000 > target/4


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    unequal_three()
    middle_gap()
    imperfect_five()
    print("Interval certificates and five-answer error allowance verified.")
