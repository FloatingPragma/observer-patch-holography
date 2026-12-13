"""Two-stock work matrix of a delivered lower, with the held reference removed."""
import json
from math import log, sqrt

import numpy as np

from . import orbital_field as f

N = 2**44
ERR = sqrt(log(16384/.01)/(2*N))+1e-9
RATES = np.array([1., 3.])
DIFFS = np.array([1-1/sqrt(5), 2/sqrt(5)])
COEFF = np.linalg.solve(1-np.cos(np.outer(DIFFS, RATES)), DIFFS**2)
# Each second derivative is a linear combination of five thirty-edge sums.
DERR = 60*ERR*np.sum(abs(COEFF))
PROFILES = np.array([[1., 0.], [0., 1.], [1., 1.]])


def positions(size):
    """Sums over all lowers and all uppers in the axial port ruler."""
    lower, _ = f.placements(size)
    upper = f.cur.WORD[:, 1] if size == 132 else np.array(f.weak.WORDS)[:, 0]
    rays = np.array(f.cur.ob.marker.frame_turns.identity.oriented_cell_frames()[0].evalf(), float).T
    z = rays@rays[f.AXIS]/(rays[f.AXIS]@rays[f.AXIS])
    return np.column_stack((lower@z, z[upper]))


def acquire(rng, name, k, field, check=False):
    """All odd probabilities, including exchanges of a lower with an upper."""
    v = f.states(name)[:, k]
    _, edges = f.placements(len(v))
    readings = []
    weights = np.array([[1., -1.]]) if check else PROFILES
    settings = (0, 1, -1, 3, -3, 5, -5, 7, -7) if check else (0, 1, -1, 3, -3)
    for z in weights@positions(len(v)).T:
        bank = []
        for q in settings:
            u = v*np.exp(1j*q*z)
            images = f.images(u[:, None], 0)[:, :, 0] if field else u[edges]
            odd = (1-(images@u.conj()).real)/2
            bank.append(rng.binomial(N, odd))
        readings.append(bank)
    return np.array(readings)


def read(counts):
    if counts.shape != (3, 5, 30) or counts.min() < 0 or counts.max() > N:
        raise ValueError("Check all three pulse profiles")
    e = counts.sum(axis=2)/N
    a, b, both = ((e[:, 1::2]+e[:, 2::2])/2-e[:, :1])@COEFF
    ab = (both-a-b)/2
    return np.array([[a, ab], [ab, b]])


def counterflow(counts):
    """Held-out opposite drives have four possible absolute phase jumps."""
    d = np.r_[DIFFS, 2*DIFFS]
    coeff = np.linalg.solve(1-np.cos(np.outer(d, [1, 3, 5, 7])), d**2)
    if counts.shape != (1, 9, 30) or counts.min() < 0 or counts.max() > N:
        raise ValueError("Check the counterflow settings")
    e = counts[0].sum(axis=1)/N
    value = coeff@((e[1::2]+e[2::2])/2-e[0])
    return value, 60*ERR*np.sum(abs(coeff))


def assess(banks):
    delta = [read(np.asarray(bank["doublet"]))-read(np.asarray(bank["held"])) for bank in banks]
    if len(delta) != 2:
        raise ValueError("Compare the two fast signs at the same slow sign")
    lower = [float(np.linalg.eigvalsh(d)[0]-5*DERR) for d in delta]
    contrast = np.linalg.eigvalsh(delta[0]-delta[1])
    control = []
    for d, bank in zip(delta, banks, strict=True):
        (u, du), (v, dv) = [counterflow(np.asarray(bank["opposite"][s])) for s in ("doublet", "held")]
        prediction = d[0, 0]+d[1, 1]-2*d[0, 1]
        control.append(dict(predicted=f.interval(prediction, 10*DERR),
                            observed=f.interval(u-v, du+dv)))
    return dict(opposite=control, increments=[d.tolist() for d in delta], floors=lower,
                contrast=[float(contrast[0]-10*DERR), float(contrast[1]+10*DERR)])


def run():
    rng = np.random.default_rng(79044661258011)
    result = {}
    for field in (False, True):
        banks = [{s: acquire(rng, s, k, field).tolist() for s in ("held", "doublet")}
                 for k in (0, 2)]
        for k, bank in zip((0, 2), banks, strict=True):
            bank["opposite"] = {s: acquire(rng, s, k, field, check=True).tolist()
                                for s in ("held", "doublet")}
        result["electrical" if field else "internal"] = dict(banks=banks, **assess(banks))
    return result


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
