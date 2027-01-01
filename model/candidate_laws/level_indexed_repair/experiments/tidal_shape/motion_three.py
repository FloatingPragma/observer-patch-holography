"""Exact controls for common motion in the three-return comparison."""
from fractions import Fraction as Q
from itertools import product
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
f = run_path(str(HERE / "five.py"))
mul, tr, lin, solve, I, positive = (f[n] for n in ("mul", "tr", "lin", "solve", "I", "positive"))


def reconstruct(g, dg, ddg, m, dm, ddm):
    positive(g)
    readings = []
    for i, j in product(range(3), repeat=2):
        u, v, w = m[i][j], dm[i][j], ddm[i][j]
        if (u, v, w) != (-m[j][i], -dm[j][i], -ddm[j][i]):
            raise ValueError("Non-skew readings")
        if u:
            r = Q(v, u)
            readings.append((r, Q(w, u) - r*r))
        elif v or w:
            raise ValueError("Zero reading changed")
    if len(set(readings)) != 1:
        raise ValueError("Need one common rate")
    rho, slope = readings[0]
    u = solve(g, lin((Q(1,2), dg), (-Q(1,2), m)))
    r = lin((Q(1,2), ddg), (-1, mul(tr(u), mul(g, u))), (-rho/2, dg))
    return rho, slope, lin((1, solve(g, r)), (-slope, I))


def generated(j, v, k, w, dw, ddw):
    # Differentiate physical vectors on the proper clock before changing units.
    a = mul(k, j)
    r = mul(tr(j), j)
    z = mul(tr(j), v)
    dr = lin((1, z), (1, tr(z)))
    ddr = lin((2, mul(tr(v), v)), (2, mul(tr(j), a)))
    g = lin((w*w, r))
    dg = lin((2*dw, r), (w, dr))
    ddg = lin((2*ddw/w, r), (3*dw/w, dr), (1, ddr))
    skew = lin((1, tr(z)), (-1, z))
    return [g, dg, ddg] + [lin((x, skew)) for x in (w, dw/w, ddw/w**2 - dw**2/w**3)]


def drift(data, b, db):
    # Both range squares and paired returns gain a factor h**2.
    # h = 1 here, b = (log h)'.
    out = []
    for z, dz, ddz in (data[:3], data[3:]):
        out.extend([z, lin((1, dz), (2*b, z)),
                    lin((1, ddz), (4*b, dz), (2*db+4*b*b, z))])
    return out


def moving_fourth():
    # A rotating/shearing basis J=I+tN with N^2=0 in a flat region.
    # The fourth probe has independent initial velocity. Reconstruct
    # the exact solution c(t) by polynomial coefficients in proper time.
    n = [[0, 1, -2], [0, 0, 0], [0, 0, 0]]
    p, v = [[2], [3], [4]], [[1], [1], [3]]
    m0 = lin((1, tr(n)), (-1, n))
    h0 = lin((1, mul(tr(n), p)), (-1, v))

    def rhs(g, m, h, c):
        return solve(g, lin((1, mul(m, c)), (-1, h)))

    a = rhs(I, m0, h0, p)
    b = lin((Q(1,2), lin((1, mul(m0, a)), (-1, mul(lin((1,n), (1,tr(n))), a)))))
    assert any(any(row) for row in b)
    for t in (Q(0), Q(1,3), Q(1), Q(2), Q(3)):
        rate = 1 + t**2
        j = lin((1,I), (t,n))
        g = lin((rate**2, mul(tr(j), j)))
        m, h = lin((rate,m0)), lin((rate,h0))
        c = lin((1,p), (t,a), (t*t,b))
        assert rhs(g,m,h,c) == lin((1/rate,a), (2*t/rate,b))
        target = lin((1,p), (t,v))
        assert mul(j,c) == target
        for direction in ([[0,0,0]] + I):
            e = tr([direction])
            q = lin((1,c), (-1,e))
            pred = mul(tr(q), mul(g,q))
            offset = lin((rate,target), (-rate,mul(j,e)))
            assert pred == mul(tr(offset), offset)
        # Common gain cannot be detected from any of the four forecasts.
        assert rhs(*(lin((rate,z)) for z in (g,m,h)),c) == rhs(g,m,h,c)
    print("Fourth tip predicted at four later marks with four ranges each")


def check():
    j = [[2, 1, -1], [0, 3, 2], [0, 0, 1]]
    v = [[1, -2, 4], [3, 2, 0], [1, 0, 2]]
    count = 0
    for x, y, w, dw, ddw in product((Q(1), Q(3,2)), repeat=5):
        k = [[x, 2, -1], [2, y, 4], [-1, 4, x-y]]
        target = solve(j, mul(lin((1/w**2, k)), j))
        data = generated(j, v, k, w, dw, ddw)
        rho = dw/w**2
        slope = ddw/w**3 - 2*dw**2/w**4
        for b, db in ((0,0), (0,2), (1,0), (1,2)):
            r, s, tide = reconstruct(*drift(data, b, db))
            assert (r, s) == (rho+2*b, slope+2*db)
            assert tide == lin((1,target), (-(rho*b+b*b+db),I))
            count += 1
    print(count, "clock, shear, scalar and drifting-speed checks")
    for bad in (generated(j, j, k, w, dw, ddw), data):
        if bad is data:
            bad[4][0][1] += 1
            bad[4][1][0] -= 1
        try:
            reconstruct(*bad)
        except ValueError as exc:
            assert str(exc) == "Need one common rate"
        else:
            raise AssertionError("Undetected unusable bracket")
    moving_fourth()


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
