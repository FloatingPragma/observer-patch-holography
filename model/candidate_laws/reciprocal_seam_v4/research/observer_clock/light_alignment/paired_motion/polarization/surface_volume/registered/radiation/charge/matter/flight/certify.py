"""Check the excess-work curvature with integer hops and residual enclosures."""

from math import comb

import numpy as np
from flint import arb, ctx
from scipy import sparse

from .. import box, plane, ring
from . import flux

SCALE = 2**49


def species(n, count, spin):
    """Integer forward exchange, rail bias and site excess in occupation order."""
    states = ring.basis(2*n, count)
    where = {bits: index for index, bits in enumerate(states)}
    if len(where) != comb(2*n, count):
        raise ValueError("Incomplete occupation basis")
    entries = []
    bias = np.zeros(len(states), dtype=np.int64)
    excess = -np.ones((len(states), n), dtype=np.int64)
    for col, bits in enumerate(states):
        if not (bits.bit_count() == count and 0 <= bits < 1 << (2*n)):
            raise ValueError("Invalid occupation")
        for start in range(2*n):
            if bits & (1 << start):
                rail, site = divmod(start, n)
                bias[col] += 2-4*rail
                excess[col, site] += 1
                for target, row in enumerate(((-1, -spin), (spin, 1))):
                    stop = (site+1) % n+target*n
                    if bits & (1 << stop):
                        continue
                    a, b = sorted((start, stop))
                    between = (1 << b)-(1 << (a+1))
                    sign = (-1)**(bits & between).bit_count()
                    new = bits ^ (1 << start) ^ (1 << stop)
                    entries.append((where[new], col, sign*row[rail]))
    i, j, v = zip(*entries, strict=True)
    return sparse.csr_matrix((v, (i, j)), shape=(len(states),)*2, dtype=np.int64), bias, excess


def integers(n, q):
    left, a, up = species(n, n+q, 1)
    right, b, down = species(n, n, -1)
    forward = sparse.kronsum(right, left, format="csr")
    bias = (a[:, None]+b[None, :]).ravel()
    excess = (up[:, None]+down[None, :]).reshape(len(bias), n)
    if not np.all(excess.sum(axis=1) == q):
        raise ValueError("Charge mismatch")
    square = (excess**2).sum(axis=1)
    if n == 3:
        return forward, bias, 3*square-q*q, 162
    if n == 4:
        alternating = excess @ np.array([1, -1, 1, -1])
        return forward, bias, 100*square-25*q*q-11*alternating**2, 3840
    raise ValueError("Check electric spectrum")


def matvec(a, x):
    if a.dtype != np.int64 or x.dtype != np.int64:
        raise TypeError("Integer witness required")
    if int(abs(a).sum(axis=1).max())*int(abs(x).max()) >= 2**63:
        raise OverflowError("Use a smaller witness scale")
    return a @ x


def dot(x, y):
    return sum(int(i)*int(j) for i, j in zip(x, y, strict=True))


def residual(n, q, energy, ground, response, proof):
    """Enclose the curvature at zero drive in a fixed spin-count block."""
    c = (arb(2)/3).sqrt()
    f, bias, w, denom = integers(n, q)
    k = (f+f.T+sparse.diags(bias, dtype=np.int64)).tocsr()
    z, y = [np.rint(x*SCALE).astype(np.int64) for x in (ground, response)]
    norm2 = arb(dot(z, z))
    norm = norm2.sqrt()
    kz, ky = matvec(k, z), matvec(k, y)
    lz, dz = matvec(f-f.T, z), -matvec(f+f.T, z)
    eigen = linear = arb(0)
    for j in range(len(z)):
        diagonal = arb(int(w[j]))/denom-energy
        eigen += (c*int(kz[j])/2+diagonal*int(z[j]))**2
        linear += (c*(int(ky[j])-int(lz[j]))/2+diagonal*int(y[j]))**2
    rho = (eigen+arb("1e-40")).sqrt()/norm
    sigma = (linear+arb("1e-40")).sqrt()/norm
    free = -4*c*sum((arb.pi()*j/n).sin() for j in range(1, n))
    second = free+proof["neutral_trial"]
    if q:
        second += proof["next_charge"]
    else:
        second += proof["spacing"]
    gap = second-energy-rho
    if not gap > arb(".01"):
        raise ArithmeticError("Cannot identify the ground branch")
    eta = 2*rho/gap
    length = (arb(dot(y, y))/norm2).sqrt()
    bound = (2*n+q)*c
    distance = (sigma+rho*length+bound*eta)/gap
    centre = c*(dot(z, dz)-2*dot(y, lz))/(2*norm2)
    error = 2*bound*(eta*(1+length)+distance)
    return dict(energy=energy+arb(0, rho.upper()), curvature=centre+arb(0, error.upper()),
                residual=rho, slope_residual=sigma, gap=gap)


def certificate(n):
    if box.PHASE_DENOMINATOR != 108:
        raise ValueError("Recheck the rational work operator")
    with ctx.workprec(192):
        proof = box.bounds((1, 1, n), pad="0")
        reports = {}
        for q in (0, 1, -1):
            k, w = ring.components(n, (n+q, n), 1)
            h = k+sparse.diags(plane.KAPPA*w)
            energy, state = flux.spectra(h)
            y = flux.response_vector(h, flux.links(n, q), energy, state)
            reports[q] = residual(n, q, arb(float(energy)), state, y, proof)
        for q in (1, -1):
            gap = reports[q]["energy"]-reports[0]["energy"]
            slope = reports[q]["curvature"]-reports[0]["curvature"]
            reports[q].update(rest=gap, slope=slope, product=gap*slope,
                              inferred=arb(2)/(3*slope))
        return reports


if __name__ == "__main__":
    for length in (4, 3):
        print(length, certificate(length))
