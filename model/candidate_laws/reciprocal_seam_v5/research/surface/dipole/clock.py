"""Calibrate the slow port response using only repeated terminal outcomes."""

from dataclasses import dataclass
from itertools import combinations

import numpy as np

from model.executable_model.carrier import CELL_SEAMS

from .... import dynamics as law
from .guide import RADIUS, TRIALS

N = 12
E = len(CELL_SEAMS)
UNIFORM = np.ones((N, N))/N
STOPS = (24, 36, 48)


def transfer(tag, *, ordered=False, exchange=True):
    """Mean over one uniformly selected attempt, or one complete ordered sweep."""
    result = np.eye(N)
    for i, j in CELL_SEAMS:
        local = np.eye(N)
        for start, end in ((i, j), (j, i)):
            terms = law.write(tag, 0, 0) if start == i else law.write(0, tag, 0)
            p = sum(abs(t.amplitude)**2 for t in terms
                    if (t.right if start == i else t.left) == tag)
            if not exchange:
                p = 0.
            local[start, end], local[start, start] = p, 1-p
        if ordered:
            result = result @ local
        else:
            result += (local-np.eye(N))/E
    return result


def observe(kernel, delay, stream):
    rng = np.random.default_rng([2026120113, 64, stream, delay])
    target = np.linalg.matrix_power(kernel, delay)
    counts = np.array([rng.multinomial(TRIALS, row/row.sum()) for row in target])/TRIALS
    if np.max(abs(counts-target)) > RADIUS:
        raise ArithmeticError("Missed terminal frequencies")
    return counts


@dataclass
class Calibration:
    modes: np.ndarray
    gain: float
    error: float
    residual: float

    def forecast(self, stop):
        return self.modes @ self.modes.T * self.gain**(stop/STOPS[0])

    def allowance(self, stop):
        """Operator norm error, including the omitted band."""
        power = stop/STOPS[0]
        if power < 1:
            raise ValueError("Earlier than calibration")
        high = self.gain+self.error
        gap = self.gain-self.error-self.residual
        drift = power*high**(power-1)*self.error
        return self.residual**power + drift + high**power*self.error/gap


def calibrate(rows):
    """Center the empirical channel. Supply neither axes, a metric nor a dimension."""
    center = np.eye(N)-UNIFORM
    m = center @ ((rows+rows.T)/2) @ center
    values, axes = np.linalg.eigh(m)
    err = N*RADIUS
    keep = abs(values) > .5*values[-1]
    if values[-1] <= 0 or np.min(abs(abs(values)-.5*values[-1])) <= 1.5*err:
        raise ValueError("Unresolved band")
    if min(values[keep]) <= 0 or np.ptp(values[keep]) > 2*err:
        raise ValueError("No common positive decay")
    return Calibration(axes[:, keep], float(np.mean(values[keep])), err,
                       float(max(abs(values[~keep])))+err)


def measured():
    return calibrate(observe(transfer(4), STOPS[0], 4))


def balanced():
    masks = np.zeros((924, N))
    for k, ids in enumerate(combinations(range(N), N//2)):
        masks[k, list(ids)] = 2/N
    return masks


def compare(cal):
    markers = np.vstack((np.eye(N), balanced()))
    ports = transfer(5)
    results = {}
    for delay in STOPS:
        predicted = cal.forecast(delay)
        held = observe(ports, delay, 5)-UNIFORM
        miss = np.linalg.norm(held-predicted, 2)
        bound = cal.allowance(delay)+N*RADIUS
        third = np.linalg.svd(held, compute_uv=False)[2]
        if not miss <= bound < third-N*RADIUS:
            raise ArithmeticError("Unresolved third component")
        results[delay] = dict(miss=float(miss), bound=bound, third=float(third),
                              worst=float(np.max(abs(markers @ (predicted-held)))))
    return results


def controls(cal):
    p = cal.modes @ cal.modes.T
    sweep = transfer(5, ordered=True)
    leakage = np.linalg.norm(p @ sweep @ (np.eye(N)-p))
    frozen = calibrate(observe(transfer(5, exchange=False), STOPS[0], 6))
    return dict(leakage=float(leakage), frozen=frozen.modes.shape[1])


if __name__ == "__main__":
    data = measured()
    print(data.modes.shape, data.gain, data.residual, controls(data))
    print(compare(data))
