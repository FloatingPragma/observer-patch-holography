"""Local spin and occupation contrasts under a zero counter, including missed returns."""

from dataclasses import dataclass
from math import ceil, log, sqrt

import numpy as np

from ....reader import Band
from ...law import Law


# The apparatus promises this upper limit on one exposure in contact units.
LIMIT = .025
# Take three nearby readings in case the return at the appointment is faint.
APPOINTMENT = 1054400000
SHIFTS = (tuple(2**j for j in range(30)) + (3*2**28, 7*2**27)
          + tuple(APPOINTMENT-k for k in (512, 256, 0)))
THIRD_APPOINTMENT = 70167200000
EXTENDED = (tuple(2**j for j in range(37))
            + tuple(THIRD_APPOINTMENT-k for k in (512, 256, 0)))
RADIUS = .02
RISK = .01


@dataclass(frozen=True)
class Pilot:
    energy: np.ndarray
    amplitudes: np.ndarray
    norm: float
    residual: float

    def predicted(self, time):
        phase = np.exp(-1j*np.asarray(time).reshape(-1, 1)*self.energy)
        local = (phase @ self.amplitudes.T).reshape(-1, 2, 2)
        xy = 2*np.sum(local[:, 0]*local[:, 1].conj(), axis=1)
        home = np.sum(abs(local)**2, axis=(1, 2))
        return np.column_stack((xy.real, xy.imag, home))

    def error(self, time):
        # Both endpoints of an expectation can move. Include basis and phase rounding.
        return 2*time*self.residual+1e-6+2e-14*time


def pilot(t):
    """Three homes, both spins. Observer C launches positive X, spin up."""
    b = Law().matter(t, "weak", [0, 0, 0]).toarray()
    if b.shape != (12, 12) or not np.allclose(b, b.conj().T, rtol=0, atol=1e-13):
        raise ValueError("Need Hermitian two-spin transport")
    b = (b+b.conj().T)/2
    e, v = np.linalg.eigh(b)
    defect = float(np.linalg.norm(v.conj().T @ v-np.eye(len(e)))) + 1e-14
    if not defect < 1e-10:
        raise ArithmeticError("Unresolved pilot basis")
    norm = float(abs(b).sum(axis=1).max())
    residual = float(np.linalg.norm(b @ v-v*e))+2*norm*defect+1e-13
    launch = (v[4]+v[10]).conj()/sqrt(2)
    return Pilot(e, v[[4, 5, 10, 11]]*launch, norm, residual)


def infer(model, readings, error, shifts=SHIFTS):
    """Keep every compatible cell on nested integer grids. No phase unwrapping."""
    data = np.asarray(readings)
    if (shifts not in (SHIFTS, EXTENDED) or data.shape != (len(shifts), 3)
            or not np.isfinite(data).all()
            or np.any(abs(data) > 1+1e-12) or np.any(data[:, 2] < 0)
            or not 0 <= error < 1):
        raise ValueError("Need the complete local contrasts")
    size = 256
    cells = np.arange(size)
    for k, (n, row) in enumerate(zip(shifts, data, strict=True)):
        if k:
            size *= 2
            cells = (2*cells[:, None]+[0, 1]).ravel()
        width = LIMIT/size
        predicted = model.predicted(n*width*(cells+.5))
        slack = error+model.error(n*LIMIT)+model.norm*n*width
        cells = cells[np.max(abs(predicted-row), axis=1) <= slack]
        if not len(cells):
            raise ValueError("No constant tick fits this pilot")
        if len(cells) >= 8192:
            break
    return Band(max(0., width*int(cells[0])-1e-16), width*(int(cells[-1])+1)+1e-16)


def comparison(t, tick, radius=RADIUS, shifts=SHIFTS):
    """Enclose the inferences for any data within radius of the exact pilot."""
    if not (0 < tick <= LIMIT and 0 < radius < .4):
        raise ValueError("Outside the pilot calibration range")
    model = pilot(t)
    rows = model.predicted(tick*np.array(shifts))
    envelope = infer(model, rows, 2*radius+model.error(LIMIT*max(shifts)), shifts)
    return {"preparation": "zero counters, neutral positive X at C, spin up",
            "shifts": shifts, "x_minus_y_home": rows.tolist(),
            "radius": radius, "risk": RISK, "tick_setting": tick,
            "shots_per_axis": ceil(2*log(6*len(shifts)/RISK)/radius**2),
            "pilot_residual": model.residual, "tick_envelope": envelope}
