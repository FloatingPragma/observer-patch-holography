"""Check both bound lines on the infinite relative coordinate, including every exit."""

from itertools import product

import numpy as np
import pytest

from . import guide, modes
from .meter import iv
from .test_emission import fibre


def cis(t):
    return iv.mpc(iv.cos(t), iv.sin(t))


def adj(z):
    return iv.mpc(z.real, -z.imag)


def dot(a, b):
    return sum(adj(z)*b.get(j, 0) for j, z in a.items())


def size(a):
    return iv.sqrt(sum(abs(z)**2 for z in a.values()))


def combine(*terms):
    out = {}
    for c, a in terms:
        for j, z in a.items():
            out[j] = out.get(j, 0)+z*c
    return out


def column(a):
    return {j: iv.mpc(float(z.real), float(z.imag)) for j, z in a.items()}


def turns(d):
    """Two active sites with the .75 waits included on both sides."""
    g = iv.pi/4
    t = iv.sqrt(g*g+d*d/4)
    cross = iv.mpc(0, g*iv.sin(t)/t)
    a = iv.mpc(iv.cos(t), d*iv.sin(t)/(2*t))
    l = ((a, cross), (cross, adj(a)))
    lo = [[cis(-g-d/2-3*d*(x+y)/4)*l[x][y] for x in (0, 1)] for y in (0, 1)]
    up = [[cis(-g)*(iv.cos(g) if x == y else iv.mpc(0, iv.sin(g)))
           for x in (0, 1)] for y in (0, 1)]
    return lo, up


def sweep(v, k, blocks, order=0, even_only=False):
    """Differentiate the lower's cell phase on the second layer only."""
    lower, upper = blocks
    phases = {j: cis(-j*k)*((-1j*j)**order) for j in (-1, 0, 1)}
    for side in (0, 1):
        out = {}
        for (x, r), amp in v.items():
            y = x+r
            a = x+(1 if x == side else -1)
            b = y+(1 if y % 2 == side else -1)
            for i, j in product((x, a), (y, b)):
                if i == j:
                    continue
                z = amp*lower[i % 2][x]
                if a != y:
                    z *= upper[j % 2][y % 2]
                if side:
                    z *= phases[i//2]
                key = (i % 2, j-i)
                out[key] = out.get(key, 0)+z
        v = out
        if even_only:
            break
    return v


def test_two_contact_bound():
    # The smaller singular value is at most sqrt(2) times the determinant modulus.
    g = iv.pi/4
    for f in (-1, 0):
        d = iv.mpf(6*f+9)/108
        t = iv.sqrt(g*g+d*d/4)
        p = (g*iv.sin(t)/t)**2
        beta = 3*d/2+2*iv.atan2(d*iv.sin(t)/(2*t), iv.cos(t))
        mu = ((1-p)*iv.cos(beta)+p)/2
        assert p < iv.mpf(".5")
        gap = 2*iv.atan2(mu, iv.sqrt(1-mu**2))-iv.mpf(".01")
        assert gap > iv.mpf("1.021")
        assert 3*iv.sqrt(2)*(.5-p) < iv.mpf(".0013")
        assert iv.cos(gap)+iv.mpf(".0013") < iv.cos(iv.mpf("1.01"))


def test_continuous_margins_and_curvature_errors():
    r = iv.mpf
    # Cover every pitch to .002. Compare each line with the other and the arc ends.
    chord = lambda t: 2*iv.sin(t/2)
    motion = r(".00142")
    assert r(".002")/iv.sqrt(2)+r("1e-10") < motion < chord(r(".00143"))
    away = chord(r(".0229")-r(".00143"))
    miss = motion/away
    assert iv.sqrt(2-2*iv.sqrt(1-miss**2)) < r(".067")
    assert (r(".382")-2*r(".067"))**2 > r(".061")
    assert (r(".278")-r(".067"))**2 > r(".0445")
    gram = r("1e-8")
    assert 2*r("1e-10")/chord(r(".0229")) < gram
    into = iv.sqrt(2/(1-gram))
    outside = into*motion/chord(r(".063"))
    assert outside < r(".032")
    assert (into*(r(".081")+r(".00136"))+outside)**2 < r(".023")
    assert (into*r(".105")+outside)**2 < r(".033")
    bound = iv.sqrt(2/(1+gram))*r(".278")-outside
    assert bound**2*r(".01")/iv.pi > r(".00041")

    # At rest use the point residual and the smaller inter-line gap.
    residual = r("1e-10")
    err = r("1e-8")
    assert iv.sqrt(2)*residual/(chord(r(".0229"))-residual) < err
    assert chord(r(".0229"))-2*residual > r(".022")
    w = (r("1e-8")+err+21*residual)/r(".022")+r("1e-8")+21*err
    assert w < r(".0000013")
    assert 43*residual+43*err+err+2*w < r(".000005")


def derivative_trial(f, trial):
    # Solve once on a larger window. The check below uses no reflecting wall.
    idx, _, u = fibre(f, np.pi)
    _, _, mid = fibre(f, np.pi/2)
    _, _, zero = fibre(f, 0)
    du = (zero+u)*.5-mid
    v = np.array([trial.get(j, 0) for j in idx])
    z = np.vdot(v, u @ v)
    a = u.toarray()-z*np.eye(len(idx))+np.outer(v, v.conj())
    return column(dict(zip(idx, np.linalg.solve(a, -(du @ v)), strict=True)))


# Enclosures of the signed inverse curvature, in sweeps per squared cell.
INERTIA = {-1: (("-.0575221", "-.0575220"), (".0575691", ".0575693")),
           0: (("-.1741496", "-.1741491"), (".1782995", ".1783000"))}


def check_derivative(f, v, w, z, blocks, line):
    assert size(w) < 21 and abs(dot(v, w)) < 1e-8
    first = sweep(v, iv.pi, blocks, 1)
    assert size(combine((1, sweep(w, iv.pi, blocks)), (-z, w), (1, first))) < 1e-8
    second = combine((1, sweep(v, iv.pi, blocks, 2)), (2, sweep(w, iv.pi, blocks, 1)))
    curve = -(adj(z)*dot(v, second)).imag
    inverse = 1/(curve+iv.mpf(["-.000005", ".000005"]))
    lo, hi = INERTIA[f][line]
    assert iv.mpf(lo) < inverse < iv.mpf(hi)


def exchange(v, k):
    return {(x, r): v[(x+r) % 2, -r]*cis(k*((x+r)//2)) for x, r in v}


@pytest.mark.parametrize("f", [-1, 0])
@pytest.mark.parametrize("pitch", [-8, -4, 0, 4, 8])
def test_gap_lines(f, pitch):
    k = iv.pi+iv.mpf(pitch)/1000
    d = iv.mpf(6*f+9)/108
    blocks = turns(d)
    charged, _ = blocks
    vectors, angles = [], []
    for line, profile in enumerate(modes.candidates(f, np.pi+pitch/1000)):
        raw = {(x, int(r)): profile[guide.X+x, guide.X+x+r]*np.sqrt(guide.CELLS)
               for x in (0, 1) for r in modes.OFFSETS}
        v = column(raw)
        v = combine((1/size(v), v))
        u = sweep(v, k, blocks)
        a = dot(v, u)
        price = iv.atan2(-a.imag, a.real)
        z = cis(-price)
        assert size(combine((1, u), (-z, v))) < 1e-10
        theta = price-5*d/2
        assert iv.mpf(".878") < theta < iv.mpf(".947")
        angles.append(theta)
        if not pitch:
            # Reflection about the even holder changes the lower's cell by -x.
            a = sweep(v, k, blocks, even_only=True)
            reflected = {(x, -r): t*(-1)**x for (x, r), t in a.items()}
            assert (-1 if line == 0 else 1)*dot(v, reflected).real > .83
            check_derivative(f, v, derivative_trial(f, raw), z, blocks, line)

        # The aligned sharp input is the adjoint of the even turn up to phase.
        for side in (0, 1):
            overlap = charged[side][0]*v[0, 1]+charged[side][1]*v[1, -1]
            assert abs(overlap) > iv.mpf(".278")
        assert size({j: t for j, t in v.items() if abs(j[1]) > 7}) < iv.mpf(".105")
        assert size(combine((.5, v), (-.5, exchange(v, k)))) < iv.mpf(".081")
        assert size({j: t*((j[0]+j[1])//2) for j, t in v.items()}) < iv.mpf("1.36")
        vectors.append(v)
    assert angles[1]-angles[0] > iv.mpf(".0229")
    pulse = {j: t*(-1)**j[0] for j, t in vectors[0].items()}
    assert abs(dot(vectors[1], pulse)) > iv.mpf(".382")
