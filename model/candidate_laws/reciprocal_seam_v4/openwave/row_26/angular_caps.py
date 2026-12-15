"""Two independently reported spin directions and the round cap they mark."""

from functools import cache
from itertools import product
from math import comb, log, sqrt, pi
from pathlib import Path
import json

import numpy as np
import sympy as sp

from . import two_units as u
from . import common_area as common

n = u.n
OUT = Path(__file__).with_suffix(".json")
DIM = np.arange(1, 5)
SPLIT = sp.diag(sp.Rational(1, 10), sp.Rational(1, 8), 1) * sp.Matrix(
    [[1, 2, 3, 4], [1, 4, 3, 0], [1, 0, 0, 0]]
)
UNIT = sp.Matrix([[15, -12, -3], [-20, 40, -20]]) / 9
BASE = sp.Matrix([[10, 16, 1]]) / 27
# All areas divided by 4πR² and all volumes by 4π²R³.
A = sp.Matrix([sp.Rational(d, d + 1) for d in range(1, 5)])
W = sp.Matrix(
    [
        sp.Rational(1, 4) - sp.Rational(comb(2 * d + 2, d + 1), 2 * 4 ** (d + 1))
        for d in range(1, 5)
    ]
)


def points():
    phi = (1 + sqrt(5)) / 2
    return np.array(
        [
            np.roll([0.0, i, j * phi], k)
            for i, j, k in product([-1, 1], [-1, 1], range(3))
        ]
    ) / sqrt(1 + phi**2)


def states(axes, d):
    """The rank-one direction vectors on the symmetric power of a doublet."""
    m = d - 1
    x, y, z = axes.T
    a = np.sqrt((1 + z) / 2)
    b = np.divide(x + 1j * y, 2 * a, out=np.ones(len(z), complex), where=a > 0)
    return np.stack([sqrt(comb(m, k)) * a ** (m - k) * b**k for k in range(d)], axis=1)


def joint(left, right, d):
    # Amplitude on the spin singlet, with the two d/N detector weights.
    a, b = states(left, d), states(right, d)
    singlet = np.diag((-1.0) ** np.arange(d))[:, ::-1] / sqrt(d)
    return abs(a.conj() @ singlet @ b.conj().T) ** 2 * d**2 / (len(a) * len(b))


def cap_volume(s):
    return (np.arcsin(np.sqrt(s)) - np.sqrt(s * (1 - s))) / (2 * pi)


@cache
def panel():
    xyz = points()
    s = (1 - xyz @ xyz.T) / 2
    grid = np.array([0, (1 - 1 / sqrt(5)) / 2, (1 + 1 / sqrt(5)) / 2, 1])
    bins = np.argmin(abs(s[:, :, None] - grid), axis=-1)
    assert np.max(abs(s - grid[bins])) < 1e-13
    frequencies = np.stack(
        [
            np.bincount(bins.ravel(), weights=joint(xyz, xyz, d).ravel(), minlength=4)
            for d in DIM
        ]
    )
    return grid, frequencies


def coefficients():
    x, y = sp.symbols("x y")
    z = sp.Matrix([0, x, y, 2 * x])
    terms = sp.Matrix.hstack(SPLIT * A, SPLIT * W, sp.ones(3, 1))
    return terms.inv() * SPLIT * z


def invert(prob):
    """Evaluate the uniform-roll moments from four aligned angular bins."""
    _, frequencies = panel()
    d = np.linalg.solve(frequencies.T, prob)
    return np.array(
        [d @ np.array(v, dtype=float).ravel() for v in (A, W)] + [d @ np.log(DIM)]
    )


def trial(weights):
    grid, h = panel()
    rates = np.array(weights, dtype=float).ravel() @ h
    a, w, z = invert(rates)
    return dict(
        angular_rates=rates.round(14).tolist(),
        a=float(a),
        w=float(w),
        aligned_w=float(rates @ cap_volume(grid)),
        unresolved=float(z),
    )


def bank():
    # Launch the same four harmonic inputs as two_units on the GHI and BFA cuts.
    bank = u.axes()
    coeff = sp.Matrix(bank["drive_for_unit_step"]).row_join(
        sp.Matrix(bank["fifth_drive"])
    )
    tangents = u.readings() * coeff
    result = {}
    for index, end in enumerate(n.REGIONS):
        rows = []
        for t in tangents.T.tolist():
            dp = u.sectors(*t[2 * index : 2 * index + 2])
            rows.append(trial((BASE + dp.T) * SPLIT))
        result[end] = rows
    return result


def equal_volume():
    # Signed small mixture of the two measured drives. Its l1 weight is 1.
    q = sp.Matrix([113, -75]) / 188
    dp = u.STRENGTH * UNIT.T * q
    dw = (dp.T * SPLIT * W)[0]
    da = (dp.T * SPLIT * A)[0]
    delta = np.array(dp, dtype=float).ravel()
    assert dw == 0 and np.all(abs(delta) < common.PROBS)
    return dict(
        drive=list(map(str, q)),
        dw=str(dw),
        da=str(da),
        dZ=float(delta @ common.SCORES),
        plus=trial((BASE + dp.T) * SPLIT),
        minus=trial((BASE - dp.T) * SPLIT),
    )


def report():
    grid, h = panel()
    z = np.log(DIM)
    matrix = np.array(SPLIT, dtype=float)
    raw = np.column_stack(
        [matrix @ h @ grid, matrix @ h @ cap_volume(grid), np.ones(3)]
    )
    eq = np.linalg.solve(raw, matrix @ z)
    gain = np.array(
        coefficients().subs({"x": log(2), "y": log(3)}), dtype=float
    ).ravel()
    blank = trial(BASE * SPLIT)
    inverse = np.linalg.inv(h)
    return dict(
        release=n.reg.RELEASE,
        manifest_sha256=n.reg.DIGEST,
        holders=json.loads(n.OUT.read_bytes())["holders"],
        unit_area="4 pi R^2",
        unit_volume="4 pi^2 R^3",
        cap_bins=grid.tolist(),
        by_dimension=h.round(14).tolist(),
        by_sector=(matrix @ h).round(14).tolist(),
        probability_error_factors=[
            float(sum(abs(inverse @ table)))
            for table in (np.array(A, float).ravel(), np.array(W, float).ravel(), z)
        ],
        sector_geometry=(matrix @ np.array(sp.Matrix.hstack(A, W), float)).tolist(),
        alpha_beta_constant=gain.tolist(),
        aligned_only_fit=eq.tolist(),
        blank=blank,
        volume_at_mean_area=float(cap_volume(blank["a"])),
        mixture=bank(),
        equal_volume=equal_volume(),
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
