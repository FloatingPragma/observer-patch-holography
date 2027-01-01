"""Independent analytic controls for two local speeds. No fitted observer data."""
from fractions import Fraction as F
from math import asin, atan, sin, cos, hypot, isclose, log, pi, sqrt, tan


def fit(u, v, slow, fast):
    # u and v are squared local speeds.
    if not 0 < u < v <= 1:
        raise ValueError("Need two distinct positive speeds, at most light speed.")
    return (v*fast-u*slow)/(v-u), u*v*(slow-fast)/(v-u)


def bounds(u, v, ds, df):
    return (v*df+u*ds)/(v-u), u*v*(ds+df)/(v-u)


def ellipse(u, n, k=1/8):
    # g=(1+k r^2) Minkowski. The trajectory is an ellipse. At r=1
    # the sum of squared semiaxes is (E^2-1)/k. Intersect both ends.
    total = ((1+k)/(1-u)-1)/k
    if total <= 2:
        raise ValueError("Outside the strictly convex direct branch.")
    q = pi/n
    term = total + cos(2*q)
    a2 = 2*total*cos(q)**2/(term+sqrt(term**2-4*total*cos(q)**2))
    b2 = total-a2
    assert 0 < a2 < 1 < b2 and isclose(cos(q)**2/a2 + (cos(q)*tan(q))**2/b2, 1)
    # In the fixed optical plane the endpoint tangent tilts toward -x.
    tilt = atan(tan(q)*a2/b2)
    assert 0 < tilt < q
    # Use the ellipse parameter at the two endpoints for the time of flight.
    energy = sqrt((1+k)/(1-u))
    flight = 2*energy*asin(sin(q)/sqrt(b2))/sqrt(k)
    estimate = 2*sin(q)/flight
    # Both direct paths stay between cos(q) and 1 in isotropic radius.
    vmin = sqrt(u)
    vmax = sqrt(1-(1+k*cos(q)**2)/energy**2)
    assert vmin**2/vmax <= estimate <= vmax
    assert abs(estimate-vmin) <= vmin*(1-(vmin/vmax)**2)+1e-13
    gradient = 2*total/(total-1)**2
    return tilt/q, -gradient*log(cos(q))


def check():
    u, v, held = F(1, 4), F(9, 16), F(4, 9)
    # Curvature only, lapse only, repulsive acceleration and a vacuum example.
    for h, a in [(F(1, 7), 0), (0, F(1, 8)), (0, F(-1, 16)), (F(1, 5), F(9, 40))]:
        slow, fast = h+a/u, h+a/v
        assert fit(u, v, slow, fast) == (h, a)
        assert fit(u, 1, slow, h+a) == (h, a)
        assert fit(u/2, v/2, slow, fast) == (h, a/2)
    assert a*(1-h) == h-h*h/2
    for bad in ((0, v), (v, v), (u, 2)):
        try:
            fit(*bad, 0, 0)
        except ValueError:
            continue
        raise AssertionError("invalid pair accepted")
    try:
        ellipse(F(1, 10), 32)  # circular threshold for k=1/8 at r=1
    except ValueError:
        pass
    else:
        raise AssertionError("degenerate orbit accepted")

    # The lapse gradient is 1/9 at r=1. Light sees exactly flat angles.
    old = 1
    for n in (12, 24, 48, 96):
        slow, ds = ellipse(u, n)
        fast, df = ellipse(v, n)
        third, dt = ellipse(held, n)
        h, a = fit(u, v, slow, fast)
        dh, da = bounds(u, v, ds, df)
        assert abs(slow-1/3) <= ds and abs(fast-7/81) <= df
        assert abs(h+1/9) <= dh and abs(a-1/9) <= da
        assert abs(h+a) <= dh+da and abs(h+a/held-third) <= dh+da/held+dt
        err = abs(h+1/9)+abs(a-1/9)
        assert 0 < err < old/3
        old = err
    # Reconstruct the redshift between r=1/2 and r=1 from local
    # ellipse readings at each midpoint. C=r on this control.
    m, n = 256, 256
    integral = 0
    for i in range(m):
        r = 0.5+(i+0.5)/(2*m)
        q = r*r/8
        h, a = fit(u, v, ellipse(u, n, q)[0], ellipse(v, n, q)[0])
        assert abs(h+a) < 1e-5
        integral += a/r/(2*m)
    expected = log(hypot(1, sqrt(1/8))/hypot(1, sqrt(1/32)))
    assert abs(integral-expected) < 1e-5
    print("Two speeds separate lapse and spatial turn. Held angles and redshift pass analytic controls.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
