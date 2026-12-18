"""Calculate the calibration exposures and the independent field profile of a release."""

import numpy as np

from ....law import charges, prices
from ..coherent import PRECISION
from ..phase import predicted
from ..route_reader import External, predict
from ..routes import TICKS, endpoint, geometry
from ..source import controls, wilson
from ..words import FULL, STRENGTH
from .reader import Settings


def check_domain(net, final, repair):
    """The residual and transport bounds use these specific carrier limits."""
    if net.level not in (1, 2, 3, 4) or not 0 <= repair.coupling <= 1/256:
        raise ValueError("Outside the filled determinant estimate")
    if len(set(final)) != 1 or len(final) != len(net.neighbours):
        raise ValueError("Need the complete settled sphere")
    r = abs(final[0].counter)
    if r not in (2, 3) or final[0].counter*final[0].hand != r*FULL:
        raise ValueError("Need a polarized input")
    return r


def pentagon(net):
    (path, _), _ = geometry(net)
    a, via, b = path
    ring = next(f for f in net.loops if 0 in f and a in f and via not in f)
    i = ring.index(0)
    if ring[(i+1) % len(ring)] != a:
        ring = ring[::-1]
        i = ring.index(0)
    ring = ring[i:]+ring[:i]
    if (len(ring) != 5 or b in ring or len(set(ring)) != 5
            or set(net.neighbours[a]) & set(net.neighbours[0])
            or set(net.neighbours[0]) & set(path) != {a}):
        raise ValueError("Need a pentagon away from the held receiver")
    return ring


def ledger(net, path, ring, p, winding, shifted):
    """Oriented electric readings before or after x fills the vacancy at A."""
    flux = np.zeros_like(net.neighbours, dtype=int)

    def transfer(x, y, amount):
        flux[x, tuple(net.neighbours[x]).index(y)] += amount
        flux[y, tuple(net.neighbours[y]).index(x)] -= amount

    for u, v in zip(path[:-1], path[1:], strict=True):
        transfer(u, v, p)
    for u, v in zip(ring, ring[1:]+ring[:1], strict=True):
        transfer(u, v, winding)
    if shifted:
        transfer(0, path[0], p)
    q = np.zeros(len(flux), dtype=int)
    q[path[-1]] = p
    q[0 if shifted else path[0]] = -p
    if np.any((flux.sum(axis=1)+q) % 13):
        raise ArithmeticError("Incompatible charged preparation")
    return flux % 13


def field(net, flux):
    local = prices()[flux].sum(axis=1)/2
    return float(local.sum()), local+local[net.neighbours].mean(axis=1)


def standards(net, final, repair, *, ticks=TICKS):
    paths, stars = geometry(net)
    ring = pentagon(net)
    price = prices()[charges(repair.branch)[3]]
    left, right = [External(controls(net, final, repair, times, star=star), envelope=True)
                   for star, times in zip(stars, ticks, strict=True)]
    first = endpoint(net, final, repair, stars[0], ticks[0], 6, -1, price)
    second = endpoint(net, final, repair, stars[1], ticks[1], 7, 1, price)
    report = predict(left, right, first, second)
    flux = ledger(net, paths[0], ring, charges(repair.branch)[3], 0, False)
    a = paths[0][0]
    residue = int(flux[a, tuple(net.neighbours[a]).index(paths[0][1])])
    q, h, clock = abs(final[0].counter), repair.coupling, ticks[0][0]
    m, s = STRENGTH[6]*q, FULL*q

    def phase(turn):
        wire = ledger(net, paths[0], ring, 0, turn, False)
        _, gf = field(net, wire)
        return predicted(left.cal.base[0, 6]-clock*2*m*h*gf[0], power=PRECISION)

    transverse = 2*clock*wilson(net, 0)[6]*(1+h*(2*s-m))
    extra = Settings(residue, predicted(transverse, power=PRECISION), phase(2), phase(5))
    return left, report, extra


def compression(net, final, repair, winding):
    """Evaluate the four retained states from the local shares of both field words."""
    (path, _), _ = geometry(net)
    ring = pentagon(net)
    p = charges(repair.branch)[3]
    a, _, b = path
    h, q = repair.coupling, abs(final[0].counter)
    m, s = STRENGTH[6]*q, FULL*q
    w = net.weight[0, 0, 0, 0]
    # The common spectators omit both active slots. B contains one extra mode.
    trace = np.full(len(final), -s)
    trace[[0, a, b]] += m
    shared = trace+trace[net.neighbours].mean(axis=1)
    diagonal, turns, fields = [], [], []
    for occupied in (0, a):
        word = ledger(net, path, ring, p, winding, occupied == a)
        total, gf = field(net, word)
        fields.append(gf)
        ordinary = trace.copy()
        ordinary[occupied] -= m
        # The ordinary vacancy costs the same on either end at zero field.
        base = total-h*(ordinary @ gf)
        v = float(net.weight[occupied, :, 0, :].sum())
        direct = 1-h*(shared[occupied]+gf[occupied])
        turns.append(wilson(net, occupied)[6]*direct)
        diagonal.extend([base, base+2*m*direct+2*h*(v-w)/3])
    average = shared+(fields[0]+fields[1])/2
    hop = np.sqrt(w)*(1-h*(average[0]+average[a])/2)
    x, y = turns
    return (np.diag(np.subtract(diagonal, diagonal[0]))
            +np.array([[0, x, 0, hop], [x, 0, hop, 0], [0, hop, 0, y], [hop, 0, y, 0]]))
