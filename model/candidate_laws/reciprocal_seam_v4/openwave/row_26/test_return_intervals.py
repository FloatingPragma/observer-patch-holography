"""Directed enclosures of the sharp price from one sweep, without a saved table.

Write F(t)=t-a(1-cos t)-b sin t. At the stated a,b, F(0)=F(x)=F'(x)=0,
F''(x)=(x-sin x)/(1-cos x)>0 and F'(0)=1-b>0. The shifted sinusoid F'
has only two zeros in a period, so F increases, decreases to zero at x,
then increases. F(t+2π)=F(t)+2π extends the lower support to all t≥0.

The launch overlap has modulus at most sqrt(P) for a detector containing
the launch. Thus averaging gives the lower support a-sqrt(P) hypot(a,b).
The two-line witness at 0,x attains it with the launch projector alone.
"""

from mpmath.ctx_iv import MPIntervalContext


def _witness(iv, x):
    # a sin x - b(1-cos x) = 1-b. Since b' = -F''(x) < 0 along
    # the family, w rises to 1/2 and the return falls strictly to zero.
    d = 1 - iv.cos(x)
    b = x * iv.sin(x) / d - 1
    w = -b / (1 - b)
    return 1 - 2 * w * (1 - w) * d, w


def _enclose(iv, p):
    lo, hi = iv.mpf("2.332"), iv.mpf(201) / 64
    assert hi < iv.pi and _witness(iv, lo)[1] > 0
    assert _witness(iv, hi)[0] < p < _witness(iv, lo)[0]
    for _ in range(68):
        mid = (lo + hi) / 2
        q, _ = _witness(iv, mid)
        if q > p:
            lo = mid
        else:
            assert q < p
            hi = mid
    x = iv.mpf([lo.a, hi.b])
    s, c = iv.sin(x), iv.cos(x)
    a = (s - x * c) / (1 - c)
    b = x * s / (1 - c) - 1
    _, w = _witness(iv, x)
    assert a > 0 and -1 < b < 0 and 0 < w < iv.mpf("0.5")
    # The witness characteristic function lies on the positive (a,-b) ray.
    u, v = 1 - w + w * c, w * s
    assert u > 0 and v > 0 and 0 in a * v + b * u
    assert 0 in u**2 + v**2 - p
    dual = a - iv.sqrt(p * (a**2 + b**2))
    assert 0 in x * w - dual and abs(x * w - dual) < iv.mpf("1e-16")
    return x, w, dual


def test_all_sharp_prices():
    from .group_return import bound

    iv = MPIntervalContext()
    iv.dps = 45
    for f in (0, -1):
        # Half the sharp electric price difference, then diagonal survival.
        d = iv.mpf((f + 3) ** 2 - f**2) / 216
        h = iv.sqrt((iv.pi / 4) ** 2 + d**2)
        stay = iv.cos(h) ** 2 + (d * iv.sin(h) / h) ** 2
        for n in range(1, 16):
            p = stay**n
            x, w, price = _enclose(iv, p)
            result = bound(n, f)
            for key, truth in (("probability", p), ("angle", x), ("weight", w)):
                assert abs(truth - result[key]) < iv.mpf("1e-10")
            assert 0 < price - result["lower"] < iv.mpf("1e-10")
