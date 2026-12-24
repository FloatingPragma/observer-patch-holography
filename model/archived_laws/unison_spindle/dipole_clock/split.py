"""Confidence sets for a common rotation, eliminating the initial oscillator."""

import json
import numpy as np
from scipy import sparse
from scipy.sparse.linalg import spsolve
from scipy.stats import norm

from . import radius
from .read import HERE
from .. import field_transfer as transfer
from ...unison_loom import relativity as kg

CUTOFF = float(norm.isf(0.01 / 36))
GROUPS = {"three": range(8, 11), "four": range(11, 15)}


def operators(t, alpha):
    """Interleaved rows are momentum balance and magnetic drift, omitting the final drift."""
    avg = sparse.lil_matrix((t + 1, 3 * t))
    avg[0, 0] = avg[t, 3 * t - 1] = 1.0
    for i in range(1, t):
        avg[i, 3 * i - 1 : 3 * i + 1] = 0.5
    avg = avg.tocsr()
    magnetic = sparse.eye(3 * t, format="csr")[1::3]
    order = np.ravel(np.column_stack((np.arange(t), t + np.arange(t))))[:-1]
    D = sparse.vstack([avg[1:] - avg[:-1], magnetic[1:] - magnetic[:-1]], format="csr")[
        order
    ]
    K = kg.H * sparse.vstack([magnetic, -avg[1:-1]], format="csr")[order]
    var = np.tile([1.0, alpha, 1.0], t) / kg.S
    # Divide the kick variance by k^2. There are two X kicks between loop probes.
    kicks = 9 * kg.ACTION**2 * kg.S * np.tile([1 / alpha, 2.0], t)[:-1]
    return D, K, var, kicks


def combination(k, alpha, prediction, free=False):
    D, K, var, kicks = operators(len(prediction) // 3, alpha)
    if free:
        D, K, kicks = D[::2], K[::2], kicks[::2]
    R = D + k * K
    cov = R @ sparse.diags(var) @ R.T + sparse.diags(k * k * kicks)
    w = spsolve(cov.tocsc(), K @ prediction)
    a, b = D.T @ w, K.T @ w
    return (
        w,
        a,
        b,
        np.array([var @ (a * a), 2 * var @ (a * b), var @ (b * b) + kicks @ (w * w)]),
    )


def observation(k, alpha, mean, y, current, magnetization, free=False):
    w, a, b, noise = combination(k, alpha, mean, free)
    fixed = w @ current if free else w[::2] @ current + w[1::2] @ np.diff(magnetization)
    if abs((a + k * b) @ mean - fixed) > 1.0e-6:
        raise ArithmeticError("broken conditional recurrence")
    return np.array([a @ y - fixed, b @ y, *noise])


def interval(coeff, k, threshold=CUTOFF):
    a, b, c, d, e = coeff
    cut = threshold**2
    A = b * b - cut * e
    B = 2 * a * b - cut * d
    C = a * a - cut * c
    if A <= 0 or B * B - 4 * A * C <= 0:
        # The complete confidence set in the physical range is determined by
        # this quadratic, even for two disconnected intervals.
        roots = np.roots([A, B, C])
        knots = (
            [0.0]
            + sorted(float(x.real) for x in roots if x.imag == 0 and 0 < x.real < 6)
            + [6.0]
        )
        intervals = []
        for left, right in zip(knots, knots[1:]):
            m = (left + right) / 2
            if (A * m + B) * m + C <= 0:
                intervals.append([left, right])
        return dict(
            allowed=intervals,
            reference=k,
            z=(a + k * b) / np.sqrt(c + d * k + e * k * k),
            coefficients=coeff.tolist(),
        )
    centre = -B / (2 * A)
    half = np.sqrt(B * B - 4 * A * C) / (2 * A)
    return dict(
        left=centre - half,
        right=centre + half,
        reference=k,
        z=(a + k * b) / np.sqrt(c + d * k + e * k * k),
        coefficients=coeff.tolist(),
    )


def compare(inst, source, y, groups=GROUPS, threshold=CUTOFF, free=False):
    results = {}
    for label, idx in groups.items():
        values = []
        k = inst["k"][idx].mean()
        if np.ptp(inst["k"][idx]) > 1.0e-10:
            raise ValueError("split reference")
        for i in idx:
            u = {name: val[..., i : i + 1] for name, val in source.items()}
            mean = kg.propagate(**u, k=np.array([k]))[:, 0]
            values.append(
                observation(
                    k, inst["alpha"][i], mean, y[:, i], u["j"][:, 0], u["m"][:, 0], free
                )
            )
        results[label] = interval(sum(values), k, threshold)
    return results


def run(receipts, manifest):
    cases = {}
    for key, info, tape, *_ in receipts:
        inst, source, err = transfer.prepare(info, tape["lo"][0] - tape["hi"][0])
        row = cases[key] = compare(inst, source, transfer.projected(tape, inst))
        print(key, row["three"]["right"], row["four"]["left"], flush=True)
    pool = {}
    for label in GROUPS:
        rows = [c[label] for c in cases.values()]
        pool[label] = interval(
            np.sum([r["coefficients"] for r in rows], axis=0), rows[0]["reference"]
        )
    return dict(manifest=manifest, cut=CUTOFF, cases=cases, pool=pool)


if __name__ == "__main__":
    data = run(radius.receipts(), radius.PIN)
    (HERE / "split.json").write_text(json.dumps(data, allow_nan=False, indent=2) + "\n")
    print(data["pool"])
