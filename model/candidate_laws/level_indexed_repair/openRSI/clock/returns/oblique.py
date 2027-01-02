"""Exact clocks for two freely falling stations on the conditional plane."""
from fractions import Fraction as Q
from math import isqrt


def root(x):
    """Positive square root in the rational test cases."""
    assert x >= 0
    y = Q(isqrt(x.numerator), isqrt(x.denominator))
    assert y*y == x
    return y


def solve(rows):
    n = len(rows)
    for j in range(n):
        i = next(i for i in range(j, n) if rows[i][j])
        rows[i], rows[j] = rows[j], rows[i]
        rows[j] = [v / rows[j][j] for v in rows[j]]
        for i in range(n):
            if i != j:
                rows[i] = [v - rows[i][j]*w for v, w in zip(rows[i], rows[j])]
    return [row[n] for row in rows]


def forward(pairs):
    g, a, b, c = solve([[-2*x*y, x, y, Q(1), -x*x-y*y] for x, y in pairs])
    assert g > 1
    u, v = [(i+g*j)/(2*(g*g-1)) for i, j in [(a, b), (b, a)]]
    p2 = u*u+v*v-2*g*u*v-c
    assert p2 > 0
    return g, p2, u, v


def reverse(g, p2, pairs):
    (x, y), (xx, yy) = pairs
    s2 = g*g-1
    a = (yy-y)/(xx-x)-g
    assert xx > x and a*a < s2
    m = root((p2/(s2-a*a)+(xx-x)**2/4)/s2)
    return (x+xx)/2-a*m, (y+yy)/2-g*a*m-s2*m


def predict(g, p2, u, v, x):
    t = x-u
    w = g*t+root((g*g-1)*t*t+p2)
    assert t+w < 0
    return v+w


def recover(early, back, first, second):
    (x, y), (xx, yy) = early
    rate = (yy-y)/(xx-x)
    assert rate > 0
    ef, er = y/rate-x, back[1]-back[0]/rate
    g, p2, u, v = forward([(t, w/rate) for t, w in first])
    r, s = reverse(g, p2, [(t/rate, w) for t, w in second])
    df, dr = v-r, s-u
    assert min(df, dr) >= 0
    plus, minus = ef-(v-u), er-(s-r)
    length, h = (plus+minus)/2, (minus-plus)/(2*(g-1))
    z = h*(g+1)
    assert length > abs(z) and 2*z*z == p2*(g+1)
    b2 = 2*(g-1)/(length*length-z*z)
    for pairs, c, d, unit, out, shift, wait in (
        (first, u, v, Q(1), rate, h, df), (second, r, s, rate, Q(1), -h, dr)
    ):
        for x, y in pairs:
            assert predict(g, p2, c, d, x/unit)*out == y
            start, stop = x/unit-c+shift, y/out-d-shift
            assert start < stop and stop+wait < 0
    return length, z, b2, df, dr, rate, g, p2, u, v, r, s


def immediate(rows):
    return solve([[m*m, m, Q(1), d*d] for m, d in rows])


def trial(z, rate, df, dr):
    length = Q(501)
    g, h, p2, k = Q(17, 8), z*Q(8, 25), Q(16), Q(32, 15)
    b2 = 2*(g-1)/(length**2-z**2)
    ca, cb, tail = Q(-13, 7), Q(9, 5), Q(400)
    alpha, beta = tail+ca, tail+cb+z

    def sh(q):
        return k*(q-1/q)/2

    def flight(q, shift):
        a, w = sh(q)+shift, sh(4*q)-shift
        assert a < w < 0 and a*a*b2 < 1
        assert (w-a)*(w-a+2*(g+1)*shift) == b2*(length**2-z**2)*a*w
        return a, w

    first, second = [], []
    for n in (48, 43, 39, 36, 31):
        a, w = flight(Q(1, n), h)
        first.append((alpha+a, rate*(beta+w+df)))
        a, w = flight(Q(1, n), -h)
        second.append((rate*(beta+a), alpha+w+dr))
    early = [(t+ca, rate*(t+length+cb+df)) for t in (-5000, -4000)]
    back = (rate*(-3000+cb), -3000+length+ca+dr)
    fitted = recover(early, back, first[:4], second[:2])
    assert fitted[:8] == (length, z, b2, df, dr, rate, g, p2)
    u, v, r, s = fitted[8:]
    assert (u, v, r, s) == (alpha+h, beta-h+df, beta-h, alpha+h+dr)
    for t, w in first[4:]:
        assert rate*predict(g, p2, u, v, t) == w
    for t, w in second[2:]:
        assert predict(g, p2, r, s, t/rate) == w

    # A common change of both early delays imitates a different slope.
    drift = [(x, y+rate) for x, y in early]
    alt = recover(drift, (back[0], back[1]+1), first[:4], second[:2])
    assert alt[:2] == (length+1, z) and alt[2] < b2 and alt[3:] == fitted[3:]

    # Prompt echoes, then pairs of distinct B events for the delayed identity.
    lam = 1-1/g**2
    echoes = []
    for n in (19, 18, 17, 16):
        q = Q(1, n)
        a, w = flight(q/4, h)
        w0, end = flight(q, -h)
        assert w == w0
        m, d = (a+end)/2, (end-a)/2
        assert m < h
        echoes.append((alpha+m, d))
        w1, finish = flight(Q(1, n-1), -h)
        delay = w1-w
        c, big = delay/(2*g), delay*g/2
        m, d = (a+finish)/2, (finish-a)/2
        left = (d-c)**2-lam*(m-h)**2
        assert left*((d-big)**2-lam*big**2) == p2*(d-c)**2
        assert left != p2
    lead, linear, constant = immediate(echoes[:3])
    center = -linear/(2*lead)
    assert (lead, center, constant-lead*center**2) == (lam, alpha+h, p2)
    m, d = echoes[-1]
    send = m-d-center
    assert d == (lead*send+root(lead*send**2+(1-lead)*p2))/(1-lead)


def check():
    for z in (5, -5):
        for rate in (Q(7, 3), Q(1), Q(11, 19)):
            for df, dr in [(0, 0), (1, 2), (Q(5, 7), Q(1, 7))]:
                trial(z, rate, df, dr)
    print("18 exact calibrations, 72 held registrations, 18 held echoes and 18 drift controls")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
