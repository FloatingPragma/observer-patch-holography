"""Operate one donor on two neighbouring finite bookings with all routes counted."""

import json

import numpy as np
from scipy.sparse import bmat, csr_matrix
from scipy.sparse.linalg import expm_multiply

from .... import survey
from ....bulk import repeat
from ...fixed_fork import fork
from ..frames import forecast as frames
from . import crossing, finite, residual


def trial(pair, residue, state):
    """The periodic column written in the frame character basis for the first tag."""
    _, bits = frames.characters(pair)
    signal = np.zeros((2, len(bits), len(residue)))
    a, b = state["rail"]
    x, y, *vector = state["correction"][residue].T
    signal[0, 0] = a*(1+x)+b*y
    signal[1, 0] = b*(1+x)+a*y
    for j in range(3):
        signal[0, 4 >> j] = -b*vector[j]
        signal[1, 4 >> j] = a*vector[j]
    return signal.ravel()*np.sqrt(state["retained"]/len(residue))


def measure(pattern, L):
    n = L**3
    pair, residue = finite.pair_bank(pattern, 0, L, True)
    source = fork.supply.price(fork.partition())[1]
    state = residual.rest(pattern, L, source)
    u = trial(pair, residue, state)
    if abs(u @ u-1) > 1e-12:
        raise ValueError("Check launch normalization")
    h = n*finite.generator(pair, residue, True)
    g = pattern.rate.min()
    link = csr_matrix(g*u[:, None])
    device = bmat([[h, link], [link.T, csr_matrix([[source]])]], format="csr")
    start = np.zeros(len(u)+1)
    start[-1] = 1.
    first, last = expm_multiply(-1j*device, start, start=32, stop=64, num=2)
    results = {}
    for stop, full in zip((32, 64), (first, last), strict=True):
        wave, ref = full[:-1], full[-1]
        power = abs(wave)**2
        occupied = power.sum()
        terminal = h.diagonal() @ power
        work = np.vdot(wave, h @ wave).real
        switch = -2*g*((u @ wave)*ref.conjugate()).real
        if abs(abs(ref)**2+occupied-1) > 1e-10 or abs(work-source*occupied-switch) > 1e-10:
            raise ValueError("Incomplete occupation or work")
        results[stop] = dict(transfer=occupied, mode=abs(u @ wave)**2,
                             cost=dict(electric=terminal, kinetic=work-terminal,
                                       donor=-source*occupied, switch=switch))
    return dict(results=results, defect=np.linalg.norm(h @ u-state["energy"]*u),
                trial_electric=h.diagonal() @ (u*u), trial_energy=u @ (h @ u))


def run():
    data = survey.recover()
    pattern, _ = repeat.recover(data, False)
    return dict(manifest=survey.screen_inputs.MANIFEST,
                extract=survey.screen_inputs.EXTRACT, contacts=survey.screen_patch.PIN,
                homes=data.homes, reports=crossing.faces(data, False)[0]["open"],
                sizes={L: measure(pattern, L) for L in (1, 2)})


if __name__ == "__main__":
    print(json.dumps(run(), allow_nan=False, default=lambda x: np.asarray(x).tolist()))
