"""Check the depth prediction with closed charge excursions and work records."""

import json

import numpy as np
from scipy.sparse.linalg import splu

from . import readout as q
from ..pair_source import loops, source
from .....openwave.joint_field.vacuum import CHI, J

LAGS = (0, 2, 3)


def deposits(chart, readers, d):
    """Start at the minimum with both charges at the roots and raw mean flux zero."""
    initial = loops.route(chart, source.positions(None, -J, 0, 0))
    factor = splu((d.T @ d).astype(float).tocsc())

    def minimum(field):
        return d @ factor.solve((d.T @ field).astype(float))

    base = minimum(initial)
    direction = np.array([1 if a < b else -1 for a, b in q.LINKS])
    writes = readers * (J*direction*np.array([1, -1]))
    delta = writes[1]-writes[0]
    if np.max(abs(d.T @ delta)) > 1e-12:
        raise ValueError("The circulation changed a charge")
    placed = base[:, None] + writes
    settled = np.stack([minimum(row) for row in placed])
    bill = CHI*((settled**2).sum(axis=1)-base @ base)
    excess = CHI*((placed**2-settled**2).sum(axis=1))
    return bill.T, excess.T, base @ writes[0]


def predicted(returns, mean):
    """Phase and magnitude from single-link records. Zero denotes a single visit."""
    variance = q.forecast(returns)[:, 1, :]/(4*CHI)
    shift = CHI*(J**2 + 2*mean)
    eta = 2*CHI*J
    rows = []
    for lag in LAGS:
        spread = variance[:, 0]
        angle = -shift
        if lag:
            angular = CHI*J**2*(returns[lag-1]-returns[lag])
            angle = angular-2*shift
            if lag == 2:
                spread = 4*variance[:, 1]
            else:
                cross = q.filters(lag)[1, 0] @ returns/(4*CHI)
                spread = 2*(spread+cross)
        rows.append(np.exp(1j*angle - eta**2*spread/2))
    return np.stack(rows, axis=1)


def observed(creation, phase, mean):
    """Time-ordered coherent displacements in the c5 apparatus."""
    rows = []
    for lag in LAGS:
        displacements = np.zeros_like(creation, dtype=complex)
        amplitude = np.ones(len(mean), complex)
        for t in ((0, lag) if lag else (0,)):
            wave = -2j*CHI*J * creation * phase**t
            product = (displacements.conj()*wave).sum(axis=-1)
            amplitude *= np.exp(1j*(product.imag-CHI*(J**2+2*mean)))
            displacements += wave
        rows.append(amplitude*np.exp(-.5*(abs(displacements)**2).sum(axis=-1)))
    return np.stack(rows, axis=1)


def run():
    chart, d, readers, returns = q.experiment()
    modes, phase = q.instrument(chart, readers)
    bill, excess, mean = deposits(chart, readers, d)
    target = predicted(returns, mean)
    measured = observed(modes[:, 0], phase, mean)
    contrast = np.log(abs(measured))
    return dict(manifest_sha256=source.waves.step.PIN, links=q.LINKS, lags=LAGS,
                static_change=bill.tolist(), extra=excess.tolist(),
                excess_ratio=(excess[:, 1]/excess[:, 0]).tolist(),
                real=measured.real.tolist(), imag=measured.imag.tolist(),
                ratio=(contrast[:, 1]/(4*contrast[:, 0])).tolist(),
                residual=float(abs(measured-target).max()))


if __name__ == "__main__":
    print(json.dumps(run(), indent=2, allow_nan=False))
