"""Synthetic calibration and signal controls on the deposited Level 1 chart.

Only this preparation uses the wiring. The inference in phase_transfer.py
receives phase increments and log visibilities, with no normal modes.
"""

import hashlib
import json
from fractions import Fraction as F
from math import comb
from pathlib import Path

HERE = Path(__file__).parent
UNIT = 10**16
WORK = 10**44
DEGREE = 540
LENGTH = 1024
LAST = 32


def nearest(x, d):
    return (2 * x + d) // (2 * d)


def verify_band(corners, faces):
    """Clear denominators and certify M > 1 off the constant vector.

    The rank-one lift has eigenvalue 2 on that vector and vanishes
    on its mass-orthogonal complement. Eliminate by leading minors.
    """
    total = sum(corners)
    matrix = [[2 * r * s for s in corners] for r in corners]
    for i, r in enumerate(corners):
        matrix[i][i] -= total * r
    for i, j in faces:
        for a, b in ((i, j), (j, i)):
            matrix[a][a] += 6 * total
            matrix[a][b] -= 6 * total
    last = 1
    for k in range(len(corners)):
        p = matrix[k][k]
        if p <= 0:
            raise ArithmeticError("Unresolved lower spectral edge")
        for i in range(k + 1, len(corners)):
            for j in range(k + 1, i + 1):
                x = matrix[i][j] * p - matrix[i][k] * matrix[j][k]
                matrix[i][j], r = divmod(x, last)
                if r:
                    raise ArithmeticError("Nonintegral elimination")
        last = p


def returns(corners, faces, source, targets, count):
    """Normalized phase increments f(n) from a unit pulse, f(-1)=f(0)."""
    now = [WORK * int(j == source) for j in range(len(faces))]
    prior = now
    table = {i: [] for i in targets}
    for _ in range(count):
        for i in targets:
            table[i].append(now[i])
        div = [0] * len(corners)
        for (i, j), v in zip(faces, now, strict=True):
            div[i] += v
            div[j] -= v
        # h^2 A^{-1} is 2/(3*corners). Round the face potentials first.
        pot = [nearest(2 * v, 3 * m) for v, m in zip(div, corners, strict=True)]
        prior, now = (
            now,
            [
                2 * x - y - pot[i] + pot[j]
                for x, y, (i, j) in zip(now, prior, faces, strict=True)
            ],
        )
    return table


def visibility(f):
    """Vacuum and a second unknown-to-the-predictor occupation profile."""
    # Expand 1/Omega = sum_j binom(2j,j) cos(phi)^(2j)/(3*4^j).
    # Construct exact Fourier coefficients, all with denominator 16^DEGREE.
    den = 16**DEGREE
    weights = [0] * (DEGREE + 1)
    for j in range(DEGREE + 1):
        coef = comb(2 * j, j) * 16 ** (DEGREE - j)
        v = comb(2 * j, j)
        for k in range(j + 1):
            weights[k] += coef * v
            v = v * (j - k) // (j + k + 1)
    # q is twice the symmetric return and m is twice the response Gram.
    q = [v + w for v, w in zip(f, [f[0]] + f[:-1], strict=True)]
    m = [9 * (2 * q[j] - q[abs(j - 1)] - q[j + 1]) for j in range(len(q) - 1)]
    # These numbers represent the real part of the ordered covariance.
    cov = [
        3
        * (
            weights[0] * m[n]
            + sum(
                w * (m[abs(n - 2 * k)] + m[n + 2 * k])
                for k, w in enumerate(weights[1:], 1)
            )
        )
        for n in range(LENGTH + LAST + 8)
    ]
    divisor = 2 * WORK * den
    # Propagate an upper bound on the step and series errors to -log|K|.
    if len(f) > 2200 or sum(weights) * 2 > den * 1100:
        raise ArithmeticError("Unexpected horizon or series norm")
    err = F(36 * 2200**2, WORK) * 36 * 3 * 1100 + 27 * F(9, 10) ** (DEGREE + 1) * 10
    if err * 3 * (LENGTH + LAST) ** 2 * UNIT >= 324:
        raise ArithmeticError("Input rounding insufficient")

    def integrate(seq):
        value = 0
        slope = seq[0]
        values = [0]
        for n in range(1, LENGTH + LAST + 1):
            value += slope
            values.append(nearest(value * UNIT, 648 * divisor))
            if n < LENGTH + LAST:
                slope += 2 * seq[n]
        return values

    changed = [
        4 * v - cov[abs(n - 7)] - cov[n + 7] for n, v in enumerate(cov[: LENGTH + LAST])
    ]
    # Occupation N(phi) = (1-cos(7 phi))/2 multiplies the real part by 2-cos(7 phi).
    divisor *= 2
    return {"vacuum": integrate([2 * x for x in cov]), "changed": integrate(changed)}


def prepare():
    history = json.loads((HERE / "history.json").read_bytes())
    meta = history["charts"][0]
    manifest = HERE.parents[2] / "reciprocal_seam" / "runs" / "manifest.json"
    if (
        hashlib.sha256(manifest.read_bytes()).hexdigest() != meta["index"]
        or json.loads(manifest.read_bytes())["release"] != meta["release"]
    ):
        raise ValueError("Release does not match the deposited chart")
    graph = history["experiment"]
    sides, faces = graph["corners"], graph["faces"]
    if len(faces) != 105:
        raise ValueError("Expected Level 1 with 105 seams")
    verify_band(sides, faces)
    a, b, t, _ = graph["seams"]

    def record(values):
        return [nearest(v * UNIT, WORK) for v in values]

    # Only two phase increments of t are used. Neither signal on t enters.
    target = returns(sides, faces, t, [t], 2)[t]
    data = {
        "release": meta["release"],
        "run_manifest_sha256": meta["index"],
        "level": meta["level"],
        "seed": meta["seed"],
        "domain": "Computed on the deposited Level 1 wiring. Integer centers in units 1e-16 with absolute radius one unit. Phase increments in units 1/12 self, 1/6 mixed. Signal entries are minus log visibility. All seams have the chart orientation.",
        "unit": UNIT,
        "target": "25-66",
        "target_initial": record(target),
        "sources": {},
    }
    for source, name in ((a, "1-3"), (b, "10-11")):
        table = returns(
            sides, faces, source, [source, t], LENGTH + LAST + 2 * DEGREE + 10
        )
        data["sources"][name] = {
            "self": record(table[source][: LENGTH + LAST + 1]),
            "mixed": record(table[t][: LENGTH // 2 + 2]),
            "signals": visibility(table[source]),
        }
    return data


if __name__ == "__main__":
    print(json.dumps(prepare(), separators=(",", ":")))
