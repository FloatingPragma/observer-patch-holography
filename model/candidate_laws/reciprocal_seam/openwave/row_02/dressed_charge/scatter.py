"""Two-stock scattering in the translation-period-two interior of the vacancy guide."""

from dataclasses import dataclass, replace
import json
from math import asin, cos, log, pi, sin, sqrt

import numpy as np

M = 1/24
CASES = (1/18, 1/4, 1/2, 1.)
X = np.array([[0., 1.], [1., 0.]])
Z = np.diag([1., -1.])
I = np.eye(2)


@dataclass(frozen=True)
class Mode:
    z: complex
    spin: np.ndarray
    side: int
    velocity: float
    coefficient: complex
    weight: float
    p: float | None
    branch: int


@dataclass(frozen=True)
class Solution:
    r: float
    energy: float
    incoming: Mode
    outgoing: tuple[Mode, ...]

    @property
    def reflected(self):
        found = [m for m in self.outgoing if m.p is not None and sin(m.p) < 0]
        if len(found) != 1:
            raise ValueError("Neutral reversal is not unique")
        return found[0]

    def amplitude(self, l, u):
        """Unnormalized wave on 0-based lower and upper sites, vanishing on coincidence."""
        l, u = np.broadcast_arrays(l, u)
        n = u-l
        out = np.zeros_like(n, dtype=complex)
        for m in (self.incoming, *self.outgoing):
            mask = n*m.side > 0
            out += mask*m.coefficient*m.spin[l % 2]*m.z**np.where(mask, n, 0)
        return out*np.exp(1j*self.r*l)


def discriminant(x):
    """82944 times the discriminant of the real cubic after removing forward motion."""
    return 331776*x**6+82944*x**5+6912*x**4-110400*x**3-6912*x*x-144*x-1


def match(r, contact=1., mass=M):
    """Incident U on the left of L. Contact rescales only the occupied swap."""
    if (not 0 < mass <= 1 or not 0 <= contact <= 2 or not 1e-5 < abs(r) < pi/2-1e-5):
        raise ValueError("Unresolved incident or contact setting")
    a = np.exp(1j*r)
    energy = mass+sin(r)
    left, right = (I+a*X)/2, (I+X/a)/2
    diag = energy*I-mass*Z
    incoming = Mode(1j*a, np.array([1., 0.]), -1, cos(r), 1., 1., pi/2+r, 1)
    roots = np.roots([1-1/a**2, 4*energy, 4*(energy**2-mass**2), 4*energy, 1-a**2])
    if min(abs(x-y) for j, x in enumerate(roots) for y in roots[:j]) < 1e-5:
        raise ValueError("A channel threshold requires separate treatment")
    modes = []
    for z in roots:
        bulk = diag+left/z+right*z
        u = np.linalg.svd(bulk)[2][-1].conj()
        u *= np.exp(-1j*np.angle(u[0]))
        if np.linalg.norm(bulk@u) > 1e-9:
            raise ArithmeticError("Inconsistent bulk recurrence")
        if abs(abs(z)-1) < 1e-8:
            p = float(np.angle(z))
            v = float((-1j*u.conj()@(right*z-left/z)@u).real)
            if abs(v) < 1e-7:
                raise ValueError("A threshold wave has no resolved current")
            side = 1 if v > 0 else -1
            branch = 1 if energy+cos(p) > 0 else -1
        else:
            p, v, branch = None, 0., 0
            side = 1 if abs(z) < 1 else -1
        modes.append(Mode(complex(z), u, side, v, 1., 0., p, branch))

    def defects(mode):
        # Four equations, two lower parities at each contact n=-1 and n=1.
        u, z = mode.spin, mode.z
        minus = u/z if mode.side < 0 else np.zeros(2)
        plus = u*z if mode.side > 0 else np.zeros(2)
        d = diag+(1-contact/2)*I
        return np.r_[d@minus+left@minus/z+contact/(2*a)*(X@plus),
                     d@plus+right@plus*z+contact*a/2*(X@minus)]

    matrix = np.column_stack([defects(m) for m in modes])
    if np.linalg.cond(matrix) > 1e8:
        raise ValueError("The contact solution is not resolved")
    coeff = np.linalg.solve(matrix, -defects(incoming))
    out = tuple(replace(m, coefficient=complex(c), weight=float(abs(c)**2*abs(m.velocity)/cos(r)))
                for m, c in zip(modes, coeff, strict=True))
    if abs(sum(m.weight for m in out)-1) > 1e-9:
        raise ArithmeticError("Outgoing current does not equal incident current")
    return Solution(r, energy, incoming, out)


SHOTS = 2**29
OBSERVABLES = 6*len(CASES)


def detect(solution, rng):
    """Incident and reversal phase counts. Keep every other outgoing channel."""
    rows = []
    for mode in (solution.incoming, solution.reflected):
        paths = []
        for mean in (-cos(mode.p), sin(mode.p)):
            n = rng.binomial(SHOTS, mode.weight)
            plus = rng.binomial(n, (1+mean)/2)
            paths.append((plus, n-plus, SHOTS-n))
        rows.append(paths)
    return rows


def infer(rows):
    """Take the neutral route counts alone. Each field is an outward interval."""
    data = np.asarray(rows)
    if (data.shape != (2, 2, 3) or not np.issubdtype(data.dtype, np.integer)
            or np.any(data < 0) or np.any(data > SHOTS)
            or np.any(data.sum(axis=-1, dtype=np.int64) != SHOTS) or np.any(data[0, :, 2])):
        raise ValueError("Incomplete incidence or return counts")
    log_budget = log(2*OBSERVABLES/.01)
    intervals = []
    for k, signals in enumerate(data):
        for j, (plus, minus, _) in enumerate(signals.tolist()):
            n = plus+minus
            if not n:
                raise ValueError("No reversal")
            mean = (-1 if k == j == 1 else 1)*(plus-minus)/n
            radius = sqrt(2*log_budget/n)+1e-10
            if mean <= radius:
                raise ValueError("Unresolved energy or wrong incidence")
            intervals.append((mean-radius, min(1., mean+radius)))
    (x, X1), (y, Y), (u, U), (v, V) = intervals
    if x <= U:
        raise ValueError("No resolved neutral energy loss")
    inv = 1/U-1/x, 1/u-1/X1
    gain = x-U, X1-u
    phase = (x*v+u*y)**2/gain[1], (X1*V+U*Y)**2/gain[0]
    pitch = (asin(x)+asin(u))**2/gain[1], (asin(X1)+asin(U))**2/gain[0]
    fraction = 1-data[1, :, 2]/SHOTS
    eps = sqrt(log_budget/(2*SHOTS))+1e-10
    if max(fraction)-min(fraction) > 2*eps:
        raise ValueError("Incompatible reversal counts")
    return dict(reversal=(float(max(fraction)-eps), float(min(fraction)+eps)),
                unit_mass=((1+y*v-X1*U)/inv[1], (1+Y*V-x*u)/inv[0]),
                continuum=(2/inv[1], 2/inv[0]), gain=gain, phase=phase, pitch=pitch)


def fit(rows, coordinate):
    """Infer J² and M from the first two settings. Compare all remaining gains."""
    if coordinate not in ("phase", "pitch"):
        raise ValueError("Expected a calibrated recoil coordinate")
    a, b = rows[:2]
    (x, X1), (y, Y) = a["gain"], b["gain"]
    (u, U), (v, V) = a[coordinate], b[coordinate]
    if v <= U or y <= X1:
        raise ValueError("Independent calibration is unresolved")
    lo, hi = (y-X1)/(V-u), (Y-x)/(v-U)
    m, M1 = (lo*u-X1)/2, (hi*U-x)/2
    residuals = [(lo*r[coordinate][0]-2*M1-r["gain"][1],
                  hi*r[coordinate][1]-2*m-r["gain"][0]) for r in rows[2:]]
    return dict(squared_gain=(lo, hi), mass=(m, M1), held_residuals=residuals)


def run():
    rng = np.random.default_rng(26612663)
    panels = [match(r) for r in CASES]
    counts = [detect(p, rng) for p in panels]
    rows = [infer(c) for c in counts]
    channels = [[(m.p, m.velocity, m.weight, m.branch) for m in p.outgoing] for p in panels]
    return dict(incidence=CASES, channels=channels, counts=counts, estimates=rows,
                phase=fit(rows, "phase"), pitch=fit(rows, "pitch"))


if __name__ == "__main__":
    print(json.dumps(run(), allow_nan=False, indent=2))
