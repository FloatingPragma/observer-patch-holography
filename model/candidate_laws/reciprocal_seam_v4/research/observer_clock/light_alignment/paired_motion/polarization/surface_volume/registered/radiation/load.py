"""An electric step left by a lower between two transfers, with both signs."""

from collections import defaultdict
from dataclasses import dataclass
from fractions import Fraction as F

import numpy as np

from .........openwave.row_26 import q_release as q
from . import bath, read


def history(chart, gates, load):
    """Read the actual signed changes after a booked lower crosses each gate."""
    electric = defaultdict(F)
    for edge, sign in zip(gates, read.LOAD[load], strict=True):
        if sign:
            donor = edge[0 if sign > 0 else 1]
            link = q.Sector([edge], {x: 5 if x == donor else 0 for x in edge}, [0])
            change, = link.fluxes[link.swaps[0, 0]]
            if change != 3*sign:
                raise ValueError("Check orientation of the booked exchange")
            q.fb.add(electric, edge, F(int(change)))
    state = electric, [F()]*len(chart.area)
    rows = []
    for t in range(4):
        e, _ = state
        rows.append([e[d] for d in gates])
        if t < 3:
            if any(d not in chart.index for d, value in e.items() if value):
                raise ValueError("Incomplete electric neighbourhood")
            state = q.fb.step(chart, state)
    return rows


def calibration(hits):
    a, hop, odd = np.asarray(hits)/read.TRIALS
    d = read.ERROR/2
    if not (d < a < 1-d and d < hop < 1-d and d < odd < .5-d):
        raise ValueError("Check contact rate and signed detuning")
    z = np.array([-d, d])
    return np.arcsin(np.sqrt(a+z))*(.5-odd+z)/(4*(hop-z))


def correction(records, load, writes, price):
    """Accumulate the electric record using just the previous field stops."""
    if not 1 <= writes <= len(records):
        raise ValueError("Missing surface appointments")
    sign = read.LOAD[load]
    value = sum(qi*round(float(e), 6) for row in records[:writes]
                for qi, e in zip(sign, row, strict=True))
    error = writes*sum(map(abs, sign))*read.GAIN_ERROR
    return -3*value*np.mean(price), 3*(abs(value)*np.ptp(price)/2+error*max(price))


def completion(chart, gates, rim):
    """Two boundary controls and two explicit conservative exterior networks."""
    c, j = bath.incidence(chart, gates, rim != "omit")
    if rim in ("omit", "fixed"):
        return c, j, np.array(chart.area)
    if rim not in ("double", "collar"):
        raise ValueError("Check field closure")
    outer = np.flatnonzero(c.sum(axis=0))
    inner = np.flatnonzero(c.sum(axis=0) == 0)
    n, m = c.shape
    # Mirror the interior. Each exposed seam now touches its mirror face,
    # directly or via an extra face with two incident seams.
    extra = len(outer) if rim == "collar" else 0
    matrix = np.zeros((2*n+extra, m+len(inner)+extra))
    drive = np.zeros((matrix.shape[1], 2))
    matrix[:n, :m], drive[:m] = c, j
    matrix[n:2*n, m:m+len(inner)] = -c[:, inner]
    if extra:
        diag = np.diag(c[:, outer].sum(axis=0))
        matrix[n:2*n, -extra:] = -c[:, outer]
        matrix[2*n:, outer] = -diag
        matrix[2*n:, -extra:] = diag
    else:
        matrix[n:2*n, outer] = -c[:, outer]
    if np.any(matrix.sum(axis=0)) or not np.all(abs(matrix).sum(axis=0) == 2):
        raise ValueError("Every seam must have a reciprocal side")
    return matrix, drive, np.r_[chart.area, chart.area, np.ones(extra)]


@dataclass(frozen=True)
class Load:
    static: float
    field: bath.Spectrum

    def phase(self, t):
        return np.exp(-1j*t*self.static)*self.field.phase(t)

    def works(self):
        return dict(static=self.static, transverse=self.field.energy().real,
                    centred=self.static+self.field.quanta @ np.sin(self.field.omega),
                    principal=self.static+self.field.energy().real,
                    elastic=np.exp(-self.field.quanta.sum()))


def solve(chart, gates, rim):
    c, j, area = completion(chart, gates, rim)
    b = c/(3*np.sqrt(area)[:, None])
    x, modes = np.linalg.eigh(b @ b.T)
    if x.min() < -1e-12 or x.max() > 4/3+1e-12:
        raise ValueError("Unstable field")
    live = x > 1e-12
    if np.linalg.norm(modes[:, ~live].T @ b) > 1e-10:
        raise ValueError("Unresolved field frequencies")
    omega = 2*np.arcsin(np.sqrt(x[live])/2)
    projected = (modes[:, live].T @ (b @ j))/np.sqrt(x[live])[:, None]
    answer = {}
    for key, sign in read.LOAD.items():
        energy = (projected @ sign)**2/12
        static = sum(abs(v) for v in sign)/12-energy.sum()
        if static < 0:
            raise ValueError("Negative static price")
        answer[key] = Load(static, bath.Spectrum(omega, energy/np.sin(omega)))
    return answer
