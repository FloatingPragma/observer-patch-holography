"""Full enrolled field after sharp pair separation, before the two leaf selectors."""

from dataclasses import dataclass
from functools import cache
import json

import numpy as np
from scipy import sparse
from scipy.linalg import eigh
from scipy.sparse.linalg import spsolve

from . import neutral_clock, pair_source

H, KAPPA = 1/3, 18
DELAYS = (1, 2, 3, 6, 1024)


@dataclass(frozen=True)
class Field:
    gradient: float
    occupations: np.ndarray
    theta: np.ndarray
    work: float

    def hand(self, n):
        """Radiative overlap alone, relative to this launch, after n free steps."""
        return complex(np.exp(self.occupations @ np.expm1(-1j*n*self.theta)))


@cache
def geometry():
    chart = neutral_clock.optical_chart("full")
    owner = {x: j for j, x in enumerate(chart.owners)}
    m = len(chart.seams)
    area = np.array(chart.areas, float)
    rows = [owner[x] for edge in chart.seams for x in edge]
    div = sparse.csr_matrix((np.tile([1., -1.], m), (rows, np.repeat(np.arange(m), 2))),
                            shape=(len(owner), m))
    i, j, s = zip(*((e, f, sign) for f, rim in enumerate(chart.curl)
                    for e, sign in rim.items()))
    curl = sparse.csr_matrix((s, (i, j)), shape=(m, len(area)))
    if (div.shape != (5113, 6789) or len(area) != 1678
            or (div @ curl).count_nonzero() or m-len(owner)+1 != len(area)-1):
        raise ValueError("Unexpected cycle space")
    # Dense only on faces. The single null vector is the area-weighted constant.
    gram = (curl.T @ curl).toarray()/np.sqrt(np.outer(area, area))
    lam, modes = eigh(gram, driver="evd")
    if abs(lam[0]) > 1e-11 or lam[1] < 1/64 or lam[-1] > 12:
        raise ValueError("Wrong number of stable positive modes")
    theta = 2*np.arcsin(H*np.sqrt(lam[1:])/2)
    theta.flags.writeable = False
    return chart, owner, area, div, curl, modes[:, 1:], theta


@cache
def response(case, charged=True):
    """Sharp writes into the zero-change field, one c3 rotation after each round."""
    chart, owner, area, div, curl, modes, theta = geometry()
    e, b = np.zeros(len(chart.seams)), np.zeros(len(area))
    work = 0.
    for row in pair_source.drive(case, charged):
        induced = curl @ b
        for i, j, d in row:
            k = chart.index[min(i, j), max(i, j)]
            step = d if i < j else -d
            work += step*(step+2*e[k]-H*induced[k])/(2*KAPPA)
            e[k] += step
        b -= H*(curl.T @ e)/area
        e += H*(curl @ b)

    q = np.zeros(len(owner))
    if charged:
        q[owner[case[0]]], q[owner[case[-1]]] = -3, 3
    np.testing.assert_allclose(div @ e, q, rtol=0, atol=1e-12)
    grounded = div[1:]
    longitudinal = grounded.T @ spsolve((grounded @ grounded.T).tocsc(), q[1:])
    gradient = longitudinal @ longitudinal/(2*KAPPA)

    a = 2*np.sin(theta/2)
    omega = np.sin(theta)/H
    x = (modes.T @ ((curl.T @ e)/np.sqrt(area)))*(H/a)
    y = modes.T @ (np.sqrt(area)*b)
    occupations = ((x-a*y/2)**2 + (np.cos(theta/2)*y)**2)/(2*KAPPA*omega)
    occupations.flags.writeable = False
    total = (e @ e + b @ (area*b) - H*e @ (curl @ b))/(2*KAPPA)
    np.testing.assert_allclose([work, gradient+occupations @ omega], total,
                               rtol=0, atol=2e-11)
    return Field(float(gradient), occupations, theta, float(work))


def run():
    reports = []
    for case in pair_source.CASES:
        field = response(case)
        hands = [field.hand(n) for n in DELAYS]
        reports.append(dict(case=case, gradient=field.gradient, work=field.work,
                            quadratic_radiation=field.work-field.gradient,
                            generator_radiation=float(field.occupations @ field.theta/H),
                            expected_quanta=float(field.occupations.sum()),
                            vacuum_probability=float(np.exp(-field.occupations.sum())),
                            delays=DELAYS, visibility=np.abs(hands).tolist(),
                            phase=np.angle(hands).tolist()))
    return reports


if __name__ == "__main__":
    print(json.dumps(run(), allow_nan=False, indent=2))
