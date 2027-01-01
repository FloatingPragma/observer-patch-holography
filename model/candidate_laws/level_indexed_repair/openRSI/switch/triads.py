"""Two free triads in phase units. Exact synthetic Jacobi controls, no settlement input."""
from fractions import Fraction as F

I = tuple(tuple(F(i == j) for j in range(3)) for i in range(3))
H = F(1, 10)


def diag(*v):
    return tuple(tuple(v[i]*a for a in r) for i, r in enumerate(I))


def mul(a, b):
    return tuple(tuple(sum(x*y for x, y in zip(row, col)) for col in zip(*b)) for row in a)


def scale(x, a):
    return tuple(tuple(x*y for y in row) for row in a)


def det(a):
    return sum(a[0][i]*(a[1][(i+1)%3]*a[2][(i+2)%3] - a[1][(i+2)%3]*a[2][(i+1)%3])
               for i in range(3))


def inv(a):
    r = tuple(tuple((a[(j+1)%3][(i+1)%3]*a[(j+2)%3][(i+2)%3] -
                     a[(j+1)%3][(i+2)%3]*a[(j+2)%3][(i+1)%3])/det(a)
                    for j in range(3)) for i in range(3))
    assert mul(a, r) == I
    return r


def pair(omega, chirp, b, gain, h=H):
    # In the principal frame C^-1 S = diag(T(1+b phi^2), T, T).
    # Fold C itself into the common, nonsingular readout at each date.
    launch = ((2, 1, 0), (0, 1, 1), (0, 0, 3))
    readings, dates = [], []
    for phi in (h, 2*h):
        t = phi*(1+chirp*phi)/omega
        assert t > 0 and 1+2*chirp*phi > 0
        dates.append(t)
        distortion = ((1+gain*phi, 2, -1), (0, 1, gain), (0, phi, -2))
        x = diag(t*(1+b*phi**2), t, t)
        c, s = distortion, mul(distortion, mul(x, launch))
        recovered = mul(inv(c), s)
        assert det(recovered) == det(s)/det(c)
        readings.append(recovered)
    transfer = mul(readings[1], inv(readings[0]))
    shape = scale(F(3)/sum(transfer[i][i] for i in range(3)), transfer)
    assert shape == diag(1+2*b*h*h/(1+2*b*h*h), 1-b*h*h/(1+2*b*h*h),
                         1-b*h*h/(1+2*b*h*h))
    return det(transfer), dates[1]/dates[0], shape


def log_bounds(x):
    # Bound the positive atanh series by its first term and a geometric sum.
    u = (x-1)/(x+1)
    assert 0 <= u < 1
    return 2*u, 2*u/(1-u*u)


def observed(omega, b, gain):
    quiet = pair(omega, F(-1, 2), F(0), gain)
    active = pair(omega, F(omega, 2), b, gain+1)
    assert active == pair(omega, F(omega, 2), b, gain+10)
    ratio, chi = active[0]/quiet[0], active[1]/quiet[1]
    assert chi != 1
    return ratio, chi


def error():
    m = 24*F(2, 3)**2*H
    return 7*m*H/6 + (F(1, 50000)+3*F(1, 100000))/H**2


def interval(data):
    ratio, chi = data
    lo, hi = log_bounds(ratio/chi**3)
    return lo/H**2-error(), hi/H**2+error()


def predict_volume(prediction, chi):
    lo, hi = (prediction[0]-error())*H**2, (prediction[1]+error())*H**2
    # 1+x <= exp(x) <= 1/(1-x) on this interval.
    assert 0 < lo < hi < 1
    return chi**3*(1+lo), chi**3/(1-hi)


def test():
    # A common normalized trace and a constant raw tide agree at O.
    b = F(2, 3)
    o, peer = observed(1, b, 1), observed(2, b, 3)
    assert o[0] != peer[0]
    window_o, window_b = (interval(x) for x in (o, peer))
    prediction = max(window_o[0], window_b[0]), min(window_o[1], window_b[1])
    assert prediction[0] < 2 < prediction[1]
    # Reserve C. Its ruler and frequency change, and the competitor retains O's tide.
    clock = F(247, 207)
    reserved = predict_volume(prediction, clock)
    held = observed(3, b, 7)
    rival = observed(3, b/9, 7)
    assert held[1] == rival[1] == clock
    assert rival[0] < reserved[0] < held[0] < reserved[1]
    print("C predicted ratio, observed, rival", *(round(float(x), 7)
          for x in (*reserved, held[0], rival[0])))
    assert len({o[0], peer[0], held[0]}) == len({o[1], peer[1], held[1]}) == 3
    c, alternative = interval(held), interval(rival)
    assert c[0] < 2 < c[1]
    assert alternative[0] < F(2, 9) < alternative[1] < prediction[0]
    assert log_bounds(held[0])[0]/H**2 > 20  # treating chi as one fails
    print("O and B predict, C allows, fixed raw tide at C allows")
    for window in (prediction, c, alternative):
        print(*(round(float(x), 6) for x in window))
    # No laboratory time readout enters the anisotropy measurement.
    for h in (H, H/2, H/4):
        shape = pair(3, F(-1), b, 5, h)[2]
        assert ((shape[0][0]-1)/h**2 == 2*b/(1+2*b*h**2)
                and (shape[1][1]-1)/h**2 == -b/(1+2*b*h**2))
    # Postmultiplying only one triad by a spurious isotropic factor
    # mimics a trace. Directional normalization cannot detect that error.
    flat = pair(1, 0, F(0), 2)
    assert flat[2] == I
    wrong_gain = F(101, 100)
    false_reading = flat[0] * det(scale(wrong_gain, I)), flat[1]
    assert interval(false_reading)[0] > 0
    # Vanishing shape in two different tides. With k=1 let phi=tan(T).
    # At each pilot mark 1+phi^2 is the square of the common gain.
    for phi in (H, 2*H):
        gain_sq = 1+phi**2
        cos_sq = 1/(1+phi**2)
        sin_sq = phi**2/(1+phi**2)
        assert (gain_sq*cos_sq, gain_sq*sin_sq) == (1, phi**2)
    # Cubic log remainder realizes the integral error coefficient.
    assert ((2*H)**3-H**3)/(6*H**2) == 7*H/6


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    test()
