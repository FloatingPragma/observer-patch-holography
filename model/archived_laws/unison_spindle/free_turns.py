"""Finite inputs to the recurrence test for the printed Spindle radar charts."""
from collections import defaultdict
from fractions import Fraction
from hashlib import sha256
import json
from types import SimpleNamespace

import numpy as np
from sympy import factorint

from . import charged_flight as cf, radar

EV = radar.cutoff_events
UNIT = EV.UNIT
DEN = 500000
CHARTS = '0402d104b7946412efe5c524b38ffa10752dd480524e93ce236cb80685085588'


def square_part(z):
    if z <= 0:
        raise ValueError("nonpositive squared duration")
    for p, power in factorint(z).items():
        z //= int(p)**(2*(power//2))
    return z


def positions(key):
    raw = (EV.HERE/"cutoff_events.json").read_bytes()
    if sha256(raw).hexdigest() != CHARTS:
        raise ValueError("unverified placement")
    return np.array(json.loads(raw)[key]["sites"], np.int64)


def appointment(key, info):
    mesh = radar.reader.layout(info)
    sites = positions(key)
    if sites.shape != (962, 4) or np.any(abs(sites) > 10*UNIT):
        raise ValueError("outside the chart")
    d = SimpleNamespace(mesh=mesh, C=radar.balance.loops(info, radar.balance.design(info)[0]))
    arrows = EV.edges(d)
    if np.any(sites[:mesh.n, 3]) or not np.all((sites[mesh.n:, 3] > 0) &
                                              (sites[mesh.n:, 3] < EV.PERIOD)):
        raise ValueError("interior offsets")
    for name, edges in arrows.items():
        i, j, t = edges.T
        delta = sites[j]-sites[i]
        dt = t*EV.PERIOD+delta[:, 3]
        length = (delta[:, :3]**2).sum(axis=1)
        if min(dt) <= 0 or np.any(dt*dt <= length):
            raise ValueError("active arrow outside cone")
        # At zero scale all interior events coincide with their closing
        # boundaries. Interpolate the optical time and displacement.
        if np.any(t+(j >= mesh.n).astype(int)-(i >= mesh.n).astype(int) < 0):
            raise ValueError("reverse link at zero scale")
        if name == "parents" and np.any(length >= (8*UNIT//10)**2):
            raise ValueError("check terminal delivery")
    hops = radar.seal_clock.distances(info["neighbors"])
    end = int(info["passes"]+hops.max()+1)
    if not ((999**end)*10 > 8*1000**end and
            999**info["passes"]*100 >= 84*1000**info["passes"] and
            1001**info["passes"]*84 <= 100*1000**info["passes"]):
        raise ValueError("periods outside checked range")
    opposite = np.asarray(radar.cutoff_dimension.proof(hops)["opposite"])
    sq = np.sum((sites[:mesh.n, :3]-sites[opposite, :3])**2, axis=1)
    for q, b in ((Fraction(999, 1000), 1), (Fraction(1), 1),
                 (Fraction(1001, 1000), Fraction(84, 100))):
        lag = b*(q*q+max(q,q**3))
        if min(map(int, sq))*Fraction(999, 1000)**2 <= (lag*UNIT)**2:
            raise ValueError("paired misses lost")
    return mesh, sites, arrows, hops


def affected(mesh, info, signs, home, slot):
    """Count appearances of one leg in each exposure through the final signs."""
    words = cf.clock.sphere._codes(info).reshape(mesh.n, -1, 3).astype(int)
    edge, = np.flatnonzero(((mesh.pair == home) & (mesh.slot == slot)).any(axis=1))
    count = np.zeros(mesh.n, int)
    out = []
    for t, sign in enumerate(signs):
        for g in mesh.visits:
            if edge in g:
                count[home] += 1
            c = words[mesh.pair[g, 0], t, mesh.slot[g, 0]]
            swap = (c//27 != c//3 % 3) & ((c//27+c//9%3)%2 == 1)
            i, j = mesh.pair[g[swap]].T
            count[i], count[j] = count[j], count[i]
        out.extend(count[sign != 0].tolist())
        count[sign != 0] = 0
    out.extend(count.tolist())
    if sum(out) != len(signs):
        raise ValueError("unaccounted occurrences")
    return sum(x*x for x in out)


def residues():
    # m is the extra low turn count. n approximates rho*m.
    m, n = 245954, 120060
    c = 2657
    if (c*(-3*m+2*n)+494)%DEN or (c*(-2*m+3*n)+1296)%DEN:
        raise ArithmeticError("phase class")
    lo, hi = Fraction(2236067977499, 10**12), Fraction(2236067977500, 10**12)
    if not lo*lo < 5 < hi*hi:
        raise ArithmeticError("unverified root")
    for root in (lo, hi):
        residuals = [c*root/12-494, c*(5+3*root)/24-1296]
        if not all(0 < x < DEN*Fraction(221, 10**8) for x in residuals):
            raise ArithmeticError("outside phase budget")
    return dict(low=m, high=n, modulus=DEN)


def collect():
    roots, settings = defaultdict(list), {}
    for key in cf.bookings():
        if not key.startswith("L2"):
            continue
        info, _, signs = cf.delivery(key)
        mesh, sites, arrows, hops = appointment(key, info)
        i, j, t = arrows["hands"].T
        delta = sites[j]-sites[i]
        time = t*UNIT+delta[:, 3]
        squares = time**2-(delta[:, :3]**2).sum(axis=1)
        if not np.array_equal(i[:mesh.n], np.arange(mesh.n)):
            raise ValueError("different leg order")
        for k, z in enumerate(squares):
            roots[square_part(int(z))].append([key, k%mesh.n, k//mesh.n, int(z)])
        settings[key] = dict(arrows=sum(map(len, arrows.values())),
                             active=int(np.count_nonzero(signs)), seals=mesh.n,
                             segments=int(len(i)*len(signs)+sum(hops.max(axis=1)+1)))
        if key == "L2-6093":
            squared = affected(mesh, info, signs, 158, 2)
    if set(settings) != {"L2-6093", "L2-7093", "L2-8093", "L2-9093"}:
        raise ValueError("unexpected settlements")
    if 1 in roots or roots[5] != [["L2-6093", 158, 2, 141192980]]:
        raise ArithmeticError("different rational relation")
    if any(5*d in roots for d in roots):
        raise ArithmeticError("mixed periods")
    repeated = [v for v in roots.values() if len(v) > 1]
    if any(r[2] == 0 for group in repeated for r in group):
        raise ArithmeticError("repeated departure")
    return dict(histories=settings, classes=len(roots), repeats=repeated, special=roots[5],
                squared=squared, congruences=residues())


if __name__ == "__main__":
    print(json.dumps(collect(), indent=2, allow_nan=False))
