"""Compare the volume integral at the pole with the shells around an interior point."""
from math import acos, atan2, cos, isclose, pi, sin, sqrt


def integrate(f, a, b, n=100):
    assert n > 0 and not n % 2
    h = (b-a)/n
    return h*(f(a)+f(b)+sum((4 if j % 2 else 2)*f(a+j*h)
                             for j in range(1, n)))/3


def shell(t, q, centre, partial=False):
    # Divide by (2L)^2. z=cos(alpha) with alpha the initial angle to increasing chi.
    def integrand(z):
        psi = atan2(sin(t)*sqrt(max(0, 1-z*z)), cos(t)*sin(centre)+sin(t)*z*cos(centre))
        x = psi/sqrt(q)
        assert 0 <= x < pi/2
        if psi == 0:
            return 0 if partial else 1
        if partial:
            return (sin(x)-x*cos(x))/(2*sqrt(q)*sin(psi))
        return sqrt(q)*sin(x)/sin(psi)
    return 2*pi*sin(t)**2*integrate(integrand, -1, 1)


def direct(t, q, centre):
    # Angular cap cut off by the geodesic ball on each polar slice.
    def slice_area(x):
        c = (cos(t)-cos(x)*cos(centre))/(sin(x)*sin(centre))
        phi = acos(max(-1, min(c, 1)))/sqrt(q)
        return 2*pi*q*sin(x)**2*(1-cos(phi))
    return integrate(slice_area, centre-t, centre+t)


def check():
    q, c, step = 2/3, pi/3, 1e-5
    for t in (0.06, 0.12, 0.22):
        # Conservative bound for remaining in the positive conditional octant.
        assert c+t < pi/2 and t/(sqrt(q-step)*sin(c-t)) < acos(sqrt(2/3))
        area = shell(t, q, c)
        vol = direct(t, q, c)
        assert isclose(integrate(lambda x: shell(x, q, c), 0, t), vol, rel_tol=2e-7)
        assert isclose((direct(t+step, q, c)-direct(t-step, q, c))/(2*step),
                       area, rel_tol=2e-7)
        dq = shell(t, q, c, True)
        dv = integrate(lambda x: shell(x, q, c, True), 0, t)
        dt = (shell(t+step, q, c)-shell(t-step, q, c))/(2*step)
        growth = dq-dt*dv/area
        assert growth > 0 and dt <= 2*cos(t)/sin(t)*area
        assert dv <= dq*(t-sin(t)*cos(t))/(2*sin(t)**2)
        measured = []
        for new_q in (q-step, q+step):
            lo, hi = t*0.95, t*1.05
            for _ in range(46):
                mid = (lo+hi)/2
                if direct(mid, new_q, c) < vol:
                    lo = mid
                else:
                    hi = mid
            x = (lo+hi)/2
            assert isclose(direct(x, new_q, c), vol, rel_tol=1e-10)
            measured.append(shell(x, new_q, c))
        assert isclose((measured[1]-measured[0])/(2*step), growth, rel_tol=2e-5)
        print("Dimensionless radius and area gain at fixed volume", t, growth)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
