"""What opening phase do the actual one-crossing signs require?"""
import json

import numpy as np
from scipy.optimize import minimize

from . import split_clock as sc

EPS = 1.e-7


def late(terms):
    """No triplet turn at opening. Allow independent phases z,w,v later."""
    a, c, b, d = (terms[:, :4]+terms[:, 4:8]).T
    e = terms[:, 8]
    base = abs(a)**2+abs(b)**2+abs(c)**2+abs(d)**2+abs(e)**2
    angles = 2*np.column_stack((a.conj()*b+c.conj()*d, a.conj()*c+b.conj()*d,
                                a.conj()*d, b.conj()*c, a.conj()*e, b.conj()*e,
                                c.conj()*e, d.conj()*e))
    return base, angles


def support(g):
    """Eliminate v analytically. Cover both other circles by interpolation."""
    step = 2*np.pi/48
    h = step/2

    def val(x, y):
        z, w = np.exp(1j*x), np.exp(1j*y)
        u = g[0]*z+g[1]*w+g[2]*z*w+g[3]*w*z.conjugate()
        v = g[4]+g[5]*z.conjugate()+g[6]*w.conjugate()+g[7]*(z*w).conjugate()
        return u.real+abs(v)

    x, y = np.meshgrid(step*np.arange(48), step*np.arange(48))
    ix = np.argmax(val(x, y))
    match = minimize(lambda t: -val(*t), [x.flat[ix], y.flat[ix]], method="Nelder-Mead",
                     options={"xatol":1.e-10, "fatol":1.e-12})
    z, w = np.exp(1j*match.x)
    v = np.exp(-1j*np.angle(g[4]+g[5]/z+g[6]/w+g[7]/(z*w)))
    point = np.array([z, w, z*w, w/z, v, v/z, v/w, v/(z*w)])
    best = (g@point).real
    x, y = x.ravel(), y.ravel()
    weight = abs(g)@np.array([1., 1., 2., 2., 0., 1., 1., 2.])
    # At any fixed v, add both 1D interpolation errors before
    # maximizing over v at the four corners. This also covers a cusp.
    for _ in range(10):
        top = np.maximum.reduce([val(x+a*2*h, y+b*2*h)
                                 for a,b in [(0,0), (0,1), (1,0), (1,1)]])+weight*h*h/2
        ok = top > best
        if not ok.any() or ok.sum() > 2048:
            break
        x = np.tile(x[ok], 4)+h*np.repeat([0,0,1,1], int(ok.sum()))
        y = np.tile(y[ok], 4)+h*np.repeat([0,1,0,1], int(ok.sum()))
        h /= 2
    return max(best, top.max())+1.e-9, point


def mixture(base, angles, p):
    """Expected log fit. Accuracy only affects power as the cap is recomputed."""
    mass = np.ones(1)
    means = base[:, None]
    for _ in range(32):
        q = np.clip(means@mass, 1.e-8, 1-1.e-8)
        gain = (p-q)/(q*(1-q))
        ceiling, point = support(gain@angles)
        correction = float(ceiling+gain@(base-q))
        if correction < 2.e-5:
            break
        means = np.column_stack((means, base+(angles@point).real))

        def objective(x):
            f = np.clip(means@x, 1.e-9, 1-1.e-9)
            score = -np.sum(p*np.log(f)+(1-p)*np.log1p(-f))
            return score, ((f-p)/(f*(1-f)))@means
        opt = minimize(objective, np.r_[mass, 0.], method="SLSQP", jac=True,
                       bounds=[(0., 1.)]*means.shape[1],
                       constraints=[dict(type="eq", fun=lambda x:x.sum()-1., jac=np.ones_like)],
                       options=dict(ftol=5.e-12, maxiter=150))
        mass = np.maximum(0., opt.x)
        if not np.all(np.isfinite(mass)) or mass.sum() == 0:
            break
        mass /= mass.sum()
        keep = mass > 1.e-9
        mass, means = mass[keep]/mass[keep].sum(), means[:, keep]
    return q, gain, max(0., correction)


def price(terms):
    """Fix forecasts, odds and the allowance for opening rotations before scoring."""
    p = sc.probability(terms, [sc.cf.LOW, 0., 0.])
    q, gain, cap = mixture(*late(terms), p)
    ix, col = sc.harmonics(terms)
    cos, sin = np.split(gain@col, 2)
    weight = np.hypot(cos, sin)[ix[:, 0] != 0].sum()
    return p, q, cap+EPS*abs(gain).sum(), weight


def score(rows, terms):
    p, q, cap, weight = price(terms)
    value = np.log(np.where(rows["plus"], p/q, (1-p)/(1-q))).sum()-cap
    return dict(count=len(rows), score=float(value), correction=float(cap), weight=float(weight))


def combine(groups):
    value = sum(g["score"] for g in groups)
    weight = sum(g["weight"] for g in groups)
    return dict(count=sum(g["count"] for g in groups), score=value, weight=weight,
                lower95=max(0., (value-np.log(20))/weight), lower99=max(0., (value-np.log(100))/weight))


def report():
    records = {}
    for key in sc.cf.bookings():
        if key.startswith("L2"):
            rows, terms = sc.panel(key)
            groups = {}
            for name, mark in [("vacancy", -1), ("double", 1), ("single", 0)]:
                pick = rows["opening"] == mark
                groups[name] = score(rows[pick], terms[pick])
            records[key] = groups
    charged = ["vacancy", "double"]
    sets = {name:[name] for name in charged+["single"]}
    sets.update(charged=charged, all=charged+["single"])
    result = {k:combine([g[name] for g in records.values() for name in names])
              for k, names in sets.items()}
    leave = {k:combine([g[name] for j,g in records.items() if k != j for name in charged])
             for k in records}
    return dict(records=records, totals=result, omit=leave)


if __name__ == "__main__":
    print(json.dumps(report(), indent=2, allow_nan=False))
