"""What can a finite bench predict forever about a single pulse returning home?"""
from collections import Counter

import sympy as sp

from .nine_doors import contacts


def return_floor(near):
    """Minimum Cesaro mean square error for every directed pulse, in pulse units."""
    n = len(near)
    a = sp.zeros(n)
    pairs = [(j, i) for j, row in enumerate(near) for i in row]
    for j, i in pairs:
        a[j, i] = 1
    if a != a.T or any(len(set(row)) != 3 for row in near):
        raise ValueError("Expected three reciprocal neighbours")
    # p has every distinct eigenvalue once. q keeps just the nonperiodic modes.
    p = a.charpoly().as_poly().sqf_part()
    z = p.gen
    q = p.exquo(sp.gcd(p, sp.Poly(z*(z-3)*(z+3), z)))
    if q.degree() == 0:
        return dict.fromkeys(pairs, sp.S.Zero)
    denom = sp.invert(p.diff(), q)
    inverse = sp.invert(sp.Poly(9-z*z, z), q)
    # Newton sums give the trace of multiplication by a polynomial modulo q.
    traces = [q.degree()]
    coeff = q.all_coeffs()
    for k in range(1, q.degree()):
        traces.append(-k*coeff[k]-sum(coeff[i]*traces[k-i] for i in range(1, k)))

    # At a root l of q, the projector is p(A) divided formally by
    # (A-l I) and then by p'(l). Compute its entries from integer walks.
    keys = [(j, j) for j in range(n)] + pairs
    walks = {key: [] for key in keys}
    power = sp.eye(n)
    for t in range(p.degree()):
        for key in keys:
            walks[key].append(power[key])
        power = a*power

    def projector(values):
        numerator = sum((sp.Poly.from_list(p.all_coeffs()[:p.degree()-t], z)*v
                         for t, v in enumerate(values)), sp.Poly(0, z))
        return numerator*denom % q

    unique = {tuple(v) for v in walks.values()}
    weights = {v: projector(v) for v in unique}
    cache = {}
    out = {}
    for j, i in pairs:
        key = tuple(walks[j, j]), tuple(walks[j, i])
        if key not in cache:
            w, h = (weights[v] for v in key)
            score = (w*w + (w*z-3*h)**2*inverse) % q
            cache[key] = sum(t*score.nth(k) for k, t in enumerate(traces))/2
        out[j, i] = cache[key]
    return out


if __name__ == "__main__":
    for level in (0, 1):
        chart = contacts(level)
        for error, count in sorted(Counter(return_floor(chart).values()).items()):
            print(len(chart), "homes,", count, "directions, MSE", error,
                  "RMS", float(error)**0.5)
