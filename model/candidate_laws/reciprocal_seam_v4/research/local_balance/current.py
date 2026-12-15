"""Distinguish a common phase impulse from transfer into the occupied background."""

import numpy as np

from ..turning_scale import frame as f
from ..two_lane import counts, guide, reader
from . import portal


def directed(bank):
    return ((-1)**bank, 0, 0)


def conditional(rho, v, bank):
    """Condition the exchange on emptying the initial donor or filling its vacancy."""
    a = np.outer(v, v.conj())
    unobserved = guide.apply(rho, f.I-a)+(1-bank)*a
    p = bank+(-1)**bank*np.trace(a @ (f.I-rho)).real
    if not 0 < p < 1:
        raise ValueError("Both outlets must occur for this comparison")
    cross = (f.I-a) @ rho @ v
    win = unobserved+(-1)**bank*np.outer(cross, cross.conj())/p
    lose = (unobserved-p*win)/(1-p)
    return float(p), win, lose


def signed(rho, probability, rng):
    """Choose one seat uniformly within each of the two opposite current outputs."""
    return [counts.draw(rng, probability*np.trace((f.I+t*f.B) @ rho).real/4) for t in (1, -1)]


def sample(filled, rng):
    out = []
    for bank, line in portal.PORTS:
        ref = counts.calibrate(rng)
        idx = 16 if bank == 0 else 48
        w = filled[4*idx:4*idx+4, 4*idx:4*idx+4]
        p, win, lose = conditional(w, f.port(bank, line), bank)
        u = f.flight(directed(bank), 3)
        out.append(dict(bank=bank, line=line, calibration=ref,
                        admitted=counts.draw(rng, p),
                        joint=signed(guide.apply(win, u), p, rng),
                        blank=signed(guide.apply(w, u), 1., rng),
                        rejected=signed(guide.apply(lose, u), 1-p, rng)))
    return out


def read(item):
    def sign(pair):
        a, b = map(counts.bounds, pair)
        return counts.difference(a, b)
    ok = counts.bounds(item["admitted"])
    gain = counts.scales(**item["calibration"])["gain"]
    delta = counts.difference(counts.ratio(sign(item["joint"]), ok), sign(item["blank"]))
    j = [2*x for x in delta]
    h = [x/2 for x in gain]
    price = counts.ratio(reader.times(h, [2*x-1 for x in ok]), j)
    return dict(admitted=ok, normalized=j, price=price)


def diagnostic(filled, bank, line):
    """Prices on both outlets and excess directed current at four stops."""
    idx = 16 if bank == 0 else 48
    w = filled[4*idx:4*idx+4, 4*idx:4*idx+4]
    v = f.port(bank, line)
    p, win, lose = conditional(w, v, bank)
    k = directed(bank)
    f0 = f.block(k)-7*f.G*f.I
    sent, failed = [float(np.trace(f0 @ (d-w)).real) for d in (win, lose)]
    readings = []
    for t in (0, 1, 3, 7):
        u = f.flight(k, t)
        readings.append([float(f.G*np.trace(f.B @ guide.apply(d, u)).real)
                         for d in ((-1)**bank*np.outer(v, v.conj()), win-w, lose-w)])
    return dict(sent=sent, failed=failed, work=p*(sent-f.G)+(1-p)*failed, readings=readings)
