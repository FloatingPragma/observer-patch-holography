"""A charge leaves one storage slot, interferes at one patch and returns."""

from math import log, sqrt

import numpy as np
from scipy.linalg import eigh

from ..contact_order.local import read
from ..internal_charge.contacts import SITES
from ..internal_charge.recoil import QUADRATURES
from .fringes import reference
from .release import EVEN, ODD

WINDOW = dict(width=1024, centres=(1024, 2048), band=.003)


def reports(s, *, bank=None, site=0, negative=False):
    """The launch and readout use only exchange signs in a single patch."""
    if s.full or not 0 <= site < SITES:
        raise ValueError("Select one patch and the invariant spin code")
    ref = np.empty((s.h.shape[0], 0)) if bank is None else bank.filled
    path = np.kron(EVEN, ODD) if negative else np.kron(ODD, EVEN)
    x = np.kron(path, np.eye(2*SITES)[:, 2*site])
    # Mix the stored input with x, also changing the common occupied inputs.
    incident = np.column_stack([ref, np.zeros(len(x))])
    held = np.eye(incident.shape[1])[-1]
    incoming = x.conj() @ incident
    incident += np.outer(x, (incoming+held)/sqrt(2)-incoming)
    parked = (held-incoming)/sqrt(2)
    values, v = eigh(s.h.toarray())
    spectral = (x.conj() @ v)[:, None]*(v.conj().T @ incident)
    width = WINDOW["width"]
    answer = []
    for t in WINDOW["centres"]:
        delays = t+np.arange(1-width, width)
        weights = (width-abs(delays-t))/width**2
        returned = np.exp(-1j*np.outer(delays, values-reference(s))) @ spectral
        p = abs(parked+QUADRATURES.conj()[:, None, None]*returned)**2/2
        base = p[:, :, :-1].sum(axis=-1) @ weights
        answer.append([base, base+p[:, :, -1] @ weights])
    return np.array(answer)


def sample(bank, trials=100_000_000, seed=311, risk=.01):
    if not isinstance(trials, int) or trials < 1 or not 0 < risk < 1:
        raise ValueError("Invalid trial plan")
    rng = np.random.default_rng(seed)
    guard = 1e-10
    error = sqrt(log(2*32/risk)/(2*trials))+guard
    result = dict(trials=trials, risk=risk, seed=seed, window=WINDOW)
    for name in ("positive", "negative"):
        p = reports(bank.s, bank=bank, negative=name == "negative")
        fit = read(p, guard, **WINDOW)
        hits = rng.binomial(trials, p)
        result[name] = dict(rates=p.tolist(), hits=hits.tolist(), ideal=fit,
                            sampled=read(hits/trials, error, **WINDOW))
    return result
