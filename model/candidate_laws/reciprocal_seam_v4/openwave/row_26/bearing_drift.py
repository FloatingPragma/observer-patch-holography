"""Can the first-order area test tolerate imperfect local clocks and dispersion?"""

import json
from pathlib import Path
import numpy as np
from . import six_radii
from ..row_27 import cell_current, dispersion_survey as survey

OUT = Path(__file__).with_suffix(".json")
PITCH = np.array([0.1, 0.4, 1.25, 2.2, 2.9, 1.8])


def design(k, w, v):
    """Columns are shape, frequency multiplier, offset, gap and transfer slopes."""
    return np.column_stack(
        (
            np.ones_like(k),
            -3 * w / (k * v),
            -3 / (k * v),
            -3 / (k * v * np.sin(w)),
            -3 * (1 - np.cos(k)) / (k * v * np.sin(w)),
        )
    )


def shifts(t, stretch, rate, offset, gap, transfer, spoiled=0.0):
    """Direct angular moments by shell integration, flat reference at t=0."""
    u, g = np.polynomial.legendre.leggauss(48)
    x = (u + 1) / 2
    f = 1 - x * x
    k = PITCH[:, None]
    w = np.arccos(0.5 + 0.5 * np.cos(k))
    wloc = (w - t * f * offset) * np.exp(-t * f * rate)
    wloc[-1] -= t * f * spoiled
    q = (1 - np.cos(wloc) - t * f * gap) / (0.5 + t * f * transfer)
    if np.any(q <= 0) or np.any(q >= 2):
        raise ValueError("outside monotone branch")
    local = np.arccos(1 - q)
    return np.log((local / k) ** 3 @ (1.5 * g * x * x * (1 + t * stretch * x * x)))


def control(A, params):
    dx = 1e-4
    j = (
        -3 * shifts(0.0, *params) + 4 * shifts(dx, *params) - shifts(2 * dx, *params)
    ) / (2 * dx)
    fitted = np.linalg.solve(A[:5], j[:5])
    return dict(
        profile=params,
        slopes=j.tolist(),
        reconstructed=fitted.tolist(),
        shape=0.6 * params[0],
        held_error=float(j[-1] - A[-1] @ fitted),
    )


def read():
    chart = json.loads(six_radii.OUT.read_bytes())["chart"]
    gates = survey.visits(chart)
    initial = dict(six_radii.launches())
    dd = initial["dephased"]
    samples = {
        s: [survey.readings(gates, initial[s] - dd, k) for k in PITCH]
        for s in ("inner", "middle", "even_inner", "dephased")
    }
    k, w = np.array([survey.invert(x) for x in samples["inner"]]).T
    currents = [cell_current.tomography(gates, x)["positive"] for x in PITCH]
    v = np.mean(currents, axis=1)
    A = design(k, w, v)
    inv = np.linalg.inv(A[:5])
    nuisance = A[:4, 1:]
    hidden = np.r_[1.0, np.linalg.solve(nuisance, -np.ones(4))]
    return dict(
        chart=chart,
        nominal_pitch=PITCH.tolist(),
        local=samples,
        currents=np.asarray(currents).tolist(),
        weights=inv[0].tolist(),
        hold=(A[-1] @ inv).tolist(),
        hidden=hidden.tolist(),
        fifth_shift=float(A[4] @ hidden),
        synthetic=[
            control(A, p)
            for p in (
                (0.0, 0.02, 0.003, 0.0004, -0.002, 0.0),
                (0.1, 0.02, 0.003, 0.0004, -0.002, 0.0),
                (0.1, 0.02, 0.003, 0.0004, -0.002, 0.01),
            )
        ],
        actual_crossings=None,
    )


if __name__ == "__main__":
    print(json.dumps(read(), indent=2, allow_nan=False))
