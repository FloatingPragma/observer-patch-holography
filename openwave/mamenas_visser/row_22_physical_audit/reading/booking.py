"""Rebook the two ends of the genuine colour contour on independent tracial stocks."""

import json
import math
from functools import lru_cache

import numpy as np
from .banks import IDENTITY, OPENWAVE, SIZES, posting, triplet_turn
from ...row_22.wilson_contour.measure import overlap

VISITS = (0, 1, 8, 64, 512, 4096)
N = 2**28


@lru_cache
def clock(labels, size):
    if size is None:
        return IDENTITY.copy()
    settings, weights = posting(size, (1 / 3, 1 / 3, 1 / 3))
    return sum(
        p * triplet_turn(labels, s) for s, p in zip(settings, weights, strict=True)
    )


def modes(matrix):
    vals, axes = np.linalg.eig(matrix)
    order = np.argsort(-abs(vals))
    vals, axes = vals[order], axes[:, order]
    assert vals[0].real > abs(vals[1]) and abs(vals[0].imag) < 1e-13
    slow = np.outer(axes[:, 0], np.linalg.inv(axes)[0])
    return vals, slow.real


def endpoint(edge):
    a, b = edge
    assert a < b and a // 12 == b // 12
    return (a % 12, b % 12)


def acquire(mutate=False):
    original = json.loads((OPENWAVE / "row_22/wilson_contour/RECORDS.json").read_text())
    rngs = [np.random.default_rng(i) for i in (222401, 222403)]
    rows = []
    for size in (*SIZES, None):
        sample = {}
        inc = clock((0, 1), size)
        vals, _ = modes(inc) if size else (np.ones(3), None)
        for board in original["boards"]:
            path = board["path"]
            link = IDENTITY.copy()
            shells = {r["hops"]: r for r in board["shells"]}
            for radius, (a, b) in enumerate(zip(path, path[1:]), 1):
                lo, hi = sorted((a, b))
                link = triplet_turn((lo, hi), math.sqrt(2)) @ link
                if radius not in shells:
                    continue
                old = shells[radius]
                near, far = [
                    clock(endpoint(e), size) for e in old["clock_edges"]
                ]
                if size:
                    va, pa = modes(near)
                    vb, pb = modes(far)
                    np.testing.assert_allclose(
                        np.sort(abs(va)), np.sort(abs(vb)), atol=2e-14
                    )
                    coeff = overlap(link, pa, pb).real
                    exponent = -math.log(va[0].real * vb[0].real)
                else:
                    coeff, exponent = 1.0, 0.0
                values = {}
                for wait in VISITS:
                    x = overlap(
                        link,
                        np.linalg.matrix_power(near, wait),
                        np.linalg.matrix_power(far, wait),
                    ).real
                    if size == 1 and str(wait) in old["native_X"]:
                        assert abs(x - old["native_X"][str(wait)]) < 2e-11
                    if wait in (1, 64, 4096):
                        p = (1 + x) / 2
                        drawn = [int(r.binomial(N, np.clip(p, 0, 1))) for r in rngs]
                        banks = [[d, N - d] for d in drawn]
                    else:
                        banks = []
                    values[str(wait)] = {"X": x, "XY_axis_X_counts": banks}
                sample[f"{board['cells']},{radius}"] = {
                    "asymptotic_coefficient": coeff,
                    "asymptotic_exponent": exponent,
                    "holds": values,
                }
        # Independent Ramsey return on the slowly decaying normalized right eigenvector.
        # With renewed banks, doing k consecutive holds gives lambda^k exactly.
        left, axis = np.linalg.eig(inc)
        i = np.argmax(left.real)
        v = axis[:, i].real
        v /= np.linalg.norm(v)
        t = 512
        amplitude = np.vdot(v, np.linalg.matrix_power(inc, t) @ v).real
        if mutate:
            amplitude = 1.0
        decays = [
            int(rng.binomial(N, np.clip((1 + amplitude) / 2, 0, 1))) for rng in rngs
        ]
        rows.append(
            {
                "bank": size or "mean",
                "one_contact_eigenvalues": vals,
                "max_singular": float(np.linalg.norm(inc, 2)),
                "slow_mode_hold": t,
                "slow_mode_amplitude": amplitude,
                "slow_mode_complete_counts": [[x, N - x] for x in decays],
                "routes": sample,
            }
        )
    return {"shots": N, "seeds": [222401, 222403], "studies": rows}
