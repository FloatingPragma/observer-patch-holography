"""Static concentric probes. Solve from a single clock calibration and a vacant beat."""

from cmath import exp
from decimal import Decimal as D, localcontext
from fractions import Fraction as F
from itertools import product
from math import pi, sin


def lapse(mass, r):
    return (1-2*mass/r).sqrt()


def add(mass, shell, r):
    assert lapse(mass, r) > shell/r
    return mass+shell*lapse(mass, r)-shell*shell/(2*r)


def wall(mass, d):
    return 2*mass/(1+lapse(mass, d))


def weigh(rate, r, s):
    return (1-rate**2)/(2/r-2*rate**2/s)


def corner(a, b, r, s, d):
    m = add(D(0), a, r)
    h = add(m, b, s)
    q, p = lapse(m, s), lapse(h, d)
    assert abs(q-b/s-lapse(h, s)) < D("1e-140")
    return m, h, wall(h, d), (q-b/s)/(q*p)


def check_clock():
    a, b = D("0.001"), D("0.002")
    r, s, d = (D(1), D(2)), (D(4), D(8)), D(16)
    c, k, t = D("2.5"), D(3), D(12)
    data = {(i, j): corner(a, b, r[i], s[j], d) for i, j in product(range(2), repeat=2)}
    m0, h0, _, _ = data[0, 0]
    # Only the localized 00 run supplies clock ratios.
    rho = lapse(m0, c)/lapse(m0, k)
    sigma = lapse(h0, t)/lapse(h0, d)
    m = weigh(rho, c, k)
    h = weigh(sigma, t, d)
    aa = r[0]*(1-lapse(m, r[0]))
    bb = s[0]*(lapse(m, s[0])-lapse(h, s[0]))
    tol = D("1e-128")
    assert abs(aa-a)+abs(bb-b) < tol
    mm = [aa-aa**2/(2*v) for v in r]
    vac = [lapse(mi, d) for mi in mm]
    w = wall(mm[1], d)-wall(mm[0], d)
    ratios = []
    for j in range(2):
        inner, outer, end = [], [], []
        for i, mi in enumerate(mm):
            q = lapse(mi, s[j])
            z = q-bb/s[j]
            inferred = (1-z*z)*s[j]/2
            p = lapse(inferred, d)
            mass, total, energy, rate = data[i, j]
            assert abs(mass-mi)+abs(inferred-total)+abs(energy-d*(1-p)) < tol
            assert abs(rate-z/(q*p)) < tol
            inner.append(q)
            outer.append(z)
            end.append(p)
        ratios.append(sum(vac)*sum(outer)/(sum(end)*sum(inner)))
        assert abs(ratios[j]*w-(data[1, j][2]-data[0, j][2])) < tol
        # A local battery restoring the same gap mass eliminates the difference.
        target = [v*(1-lapse(m0, v)) for v in r]
        assert abs(corner(target[1], b, r[1], s[j], d)[2]-data[0, j][2]) < tol
    delta = (ratios[1]-ratios[0])*w
    assert abs(delta-sum((-1)**(i+j)*v[2] for (i, j), v in data.items())) < tol
    lead = a*a*b*(1/r[0]-1/r[1])*(1/s[0]-1/s[1])/2
    assert 1 < delta/lead < 1+6*max(a/r[0], b/s[0])
    tidal = 2*data[1, 1][1]/t**3
    print(f"Clock ratios {rho:.12f}, {sigma:.12f}. Vacuum split {w:.12g}")
    print(f"K={delta:.12g}, K/leading={delta/lead:.12f}, K/vac={delta/w:.12g}")
    print(f"Exterior radial tide, 11, in c^2/L^2: {tidal:.12g}")
    return delta, data


def echo(delta, data):
    # Add actual opposite corners for equal halves, remove only a common phase.
    pair = {(i, j): (v[2]+data[1-i, 1-j][2])/2 for (i, j), v in data.items()}
    avg = sum(pair.values())/4
    for angle in (0, pi/3, pi, 2*pi):
        amp = {key: exp(-1j*angle*float((value-avg)/delta))/2 for key, value in pair.items()}
        xx = sum(amp[1-i, 1-j].conjugate()*v for (i, j), v in amp.items())
        yz = sum(amp[1-i, j].conjugate()*v*1j*(-1)**(i+j) for (i, j), v in amp.items())
        conc = 2*abs(amp[0, 0]*amp[1, 1]-amp[1, 0]*amp[0, 1])
        assert abs(xx-1)+abs(yz-sin(angle/2))+abs(conc-abs(yz)) < 1e-12
        for overlap in (0, 0.5, 1):
            rho = {(a, b): v*w.conjugate()*(1 if a[0] == b[0] else overlap)
                   for a, v in amp.items() for b, w in amp.items()}
            measured = sum(
                rho[(i, j), (1-i, 1-j)] for i, j in amp)
            assert abs(measured-overlap) < 1e-12


def uniform():
    # Conservative rational SI envelope. No reliance on double-precision differences.
    g = F(668, 10**13)
    cmin, cmax = 299000000, 300000000
    hmin = F(105, 10**36)
    mass, length, time = F(1, 10**12), F(1, 10**5), 10**12
    eps = g*mass/(length*cmin**2)
    assert eps < F(8, 10**35)
    rate = mass*cmax**2/hmin
    assert rate*time*5*(16*eps)**2/(1-16*eps) < F(7, 10**15)
    assert rate*time*5*(16*eps)**3/(1-16*eps) < F(9, 10**48)
    print("Total statistical distance upper bounds, all orders vs Newton and 1PN: 7e-15, 9e-48")


def lab():
    g, c, hbar = D("6.67430e-11"), D(299792458), D("1.054571817e-34")
    a = g*D("1e-14")/c**2
    r = D("1e-4")
    s = 4*r
    d = 16*r

    def value(x, y):
        return corner(a, a, x, y, d)[2]

    delta = value(r, s)+value(2*r, 2*s)-value(r, 2*s)-value(2*r, s)
    rate = delta*c**4/(g*hbar)
    first = a**3*c**4/(8*r*s*g*hbar)
    assert 0 < rate-first < 6*a/r*first
    assert D("1e-39") < rate < D("2e-39")
    print(f"Illustrative SI phase rate {rate:.12g} rad/s, pi hold {pi/float(rate):.6g} s")


def check():
    with localcontext() as context:
        context.prec = 190
        echo(*check_clock())
        lab()
    uniform()


if __name__ == "__main__":
    check()
