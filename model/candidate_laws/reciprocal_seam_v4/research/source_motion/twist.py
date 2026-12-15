"""Two receivers in the physical occupation basis with a charged analogue phase."""

from math import log, sqrt

import numpy as np
from scipy.special import betainc

from ..native_pairs import clocks
from . import forecast, guide, physical, pulse, reference


def reference_state(f, phase):
    """Compress only to the common reachable subspace of the two full matrices."""
    a = physical.operator(f, 2, 0, enabled=False).toarray()
    b = physical.operator(f, 2, 0, phase=phase).toarray()
    columns = np.eye(len(a), dtype=complex)[:, :1]
    while True:
        candidates = np.column_stack((a @ columns, b @ columns))
        residual = candidates-columns @ (columns.conj().T @ candidates)
        u, s, _ = np.linalg.svd(residual, full_matrices=False)
        new = u[:, s > 1e-10]
        if not new.shape[1]:
            break
        columns = np.linalg.qr(np.column_stack((columns, new)))[0]
    x = columns[0].conj()
    h0, h1 = [columns.conj().T @ h @ columns for h in (a, b)]
    reduction = max(np.linalg.norm(h @ columns-columns @ q)
                    for h, q in ((a, h0), (b, h1)))
    if reduction > 1e-10:
        raise ValueError("A physical occupation escaped the subspace")
    for t in betainc(9, 5, np.arange(1, reference.STEPS+1)/reference.STEPS):
        e, v = np.linalg.eigh(h0+t*(h1-h0))
        x = v @ (np.exp(-1j*e)*(v.conj().T @ x))
    y = columns @ x
    values, states = np.linalg.eigh(b)
    if abs(np.linalg.norm(y)-1) > 1e-9 or values[1]-values[0] < 1e-7:
        raise ValueError("Invalid reference")
    leakage = np.linalg.norm(states[:, 1:].conj().T @ y)
    return y, dict(columns=len(x), residual=float(reduction), leakage=float(leakage))


def frequencies(f, holds):
    phase = clocks.electric()[0, 0]**holds
    ref, audit = reference_state(f, phase)
    empty = physical.basis(2, 0)[0]
    charged = physical.basis(2, 1)[0]
    x = guide.prepare(f)[0]
    offers = [guide.beam(j, x, 2) for j in (0, 1)]
    readers = [pulse.annihilate(np.r_[port, np.zeros(4)])[np.ix_(empty, charged)]
               for port in offers]
    injected = sum(readers).conj().T @ ref/sqrt(2)
    accepted = float(np.linalg.norm(injected)**2)
    if accepted < .25 or audit["leakage"] > 2e-8:
        raise ValueError("Missing or unresolved launch")
    e, v = np.linalg.eigh(physical.operator(f, 2, 1, phase=phase).toarray())
    initial = v.conj().T @ injected/sqrt(accepted)
    rates = []
    for t in reference.WAITS:
        y = v @ (np.exp(-1j*t*e)*initial)
        a, b = [m @ y for m in readers]
        rates.append([float(np.linalg.norm(a+s*b)**2/2) for s in (1, -1, -1j, 1j)])
    return rates, dict(**audit, accepted=accepted)


def sample(predictions):
    n = forecast.TRIALS
    rng = np.random.default_rng(forecast.SEED)
    rates = len(predictions)*4*len(reference.WAITS)
    eps = sqrt(log(2*rates/.01)/(2*n))+1e-6
    rows = []
    for plan in predictions:
        p, check = frequencies(plan["field"], plan["holds"])
        hits = rng.binomial(n, p)
        result = reference.difference(hits, n, eps)
        rows.append(dict(**plan, audit=check, measured=result, hits=hits.tolist()))
    return dict(trials=n, seed=forecast.SEED, rates=rates, error=eps, rows=rows)
