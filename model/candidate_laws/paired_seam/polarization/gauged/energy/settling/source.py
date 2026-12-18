"""Calculate withheld work and the Born probabilities of the remote scale."""

from dataclasses import replace

import numpy as np

from .bank import challenge, receivers
from .coherent import BASES, PRECISION, Instrument, Panel, design
from .neighbours import MASKS
from .phase import predicted
from .words import FULL, STRENGTH


def wilson(net, a):
    """The diagonal of the spin transport has opposite signs on the two spins."""
    return np.tile(np.sqrt(net.on_site[a])*[1., -1.], 5)


def controls(net, final, repair, ticks=(.011, .0095, .0125), *, star=None):
    """Generate two extra reference settings for each mode of A."""
    cal, _, _ = challenge(net, final, repair, ticks, star=star)
    a, _ = receivers(net) if star is None else star
    m = np.array(STRENGTH)*abs(final[a].counter)
    hop = wilson(net, a)
    # The other component at 0 couples only to the local mean at A.
    # Rotate the source basis for both arms of this diagonal instrument.
    rows = []
    for sign in (1, -1):
        row = np.empty(10)
        for j in range(10):
            i = 2 if j < 2 else 0
            changed = m[j]+sign*hop[j]
            row[j] = cal.base[0, i]-ticks[0]*2*repair.coupling*m[i]*changed/3
            predicted(row[j])
        rows.append(row)
    return Instrument(replace(cal, error=predicted(0., power=PRECISION).high), *rows)


def action(net, final, repair, source, tick=.011):
    """Apply the compression of H minus the mean in the unperturbed word."""
    a, _ = receivers(net)
    mag = abs(final[a].counter)
    s = FULL*mag
    m = np.array(STRENGTH)*mag
    hop = wilson(net, a)
    h = repair.coupling
    index = np.arange(len(MASKS))
    diagonal = (2*MASKS-1) @ m

    def local(vector):
        out = diagonal*vector
        for j, t in enumerate(hop):
            out += t*vector[index ^ (1 << j)]
        return out

    k = local(source)
    square = local(k)
    exchange = (2*h/3)*net.weight[a, :, 0, :].sum()*MASKS.sum(axis=1)
    return tick*((1+h*s)*(k+s*source)-h/2*(square-(s*s+hop@hop)*source)+exchange*source)


def probabilities(source):
    """Compute the 16 separate word distributions. No source vector enters the reader."""
    if source.shape != (len(MASKS),) or not abs(np.vdot(source, source)-1) < 1e-12:
        raise ValueError("Need a normalized amplitude for the source word")
    result = []
    for row in BASES:
        v = source.copy()
        for j in np.flatnonzero(row):
            a, b = v.reshape(-1, 2, 1 << j).transpose(1, 0, 2)
            v = np.stack((a+b, a-b), axis=1).ravel()/np.sqrt(2.)
        result.append(abs(v)**2)
    return np.array(result)


def example(net, final, repair, *, verbose=False):
    settings = controls(net, final, repair)
    record = {}
    if verbose:
        cal = settings.standard
        record["standard_phases"] = np.concatenate(
            (cal.base.ravel(), cal.reverse.ravel(), cal.single.ravel(),
             settings.plus, settings.minus)).tolist()
        record["last_power"] = PRECISION
    if settings.standard.separation() <= 40*settings.standard.error+4*settings.standard.padding():
        return {"resolved": False, **record}
    # Enclose every possible accepted calibration. The design covers all
    # midpoint scores in the resulting intervals, before the first unknown.
    wide = replace(settings, standard=replace(settings.standard, error=2*settings.standard.error))
    table = wide.coefficients().table()
    results = []
    for mask in (1, 3):
        for sign in (1, -1):
            v = np.zeros(len(MASKS))
            v[0], v[mask] = 1/np.sqrt(2.), sign/np.sqrt(2.)
            mean = float(v @ action(net, final, repair, v))
            records = probabilities(v)
            lo, hi = np.einsum("sij,sj->i", table, records)/len(BASES)
            if not lo <= mean <= hi:
                raise ArithmeticError("Missed the withheld work of a coherent source")
            results.append({"other_word": mask, "relative_sign": sign,
                            "withheld": mean, "lower": float(lo), "upper": float(hi)})
    panel = Panel(settings.standard, envelope=True)
    return {"resolved": True, "design": design(table, panel), "means": results, **record}
