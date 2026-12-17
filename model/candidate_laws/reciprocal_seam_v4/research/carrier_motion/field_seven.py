"""Seven tagged positions bound the dimension even with quadratic detectors."""

import json
from itertools import combinations, combinations_with_replacement
from math import log, sqrt

import numpy as np
from flint import fmpz_mat

from . import field_positions as f
from .registration import HERE, digest


def det(A):
    return int(fmpz_mat(A.tolist()).det())


def bound(A, unit):
    # Exact lower bound for the least singular value via inverse Frobenius norm.
    # Here A is an integer matrix, and the observations are A/unit.
    B = fmpz_mat(A.tolist()).inv()
    e = sum(q * q for q in B.entries()) * unit**2
    k = int(10**8 / sqrt(float(e)))
    while k * k * e >= 10**16:
        k -= 1
    return k / 10**8


def panel(row, den, shots, h, eps):
    # Six entries returned at each of seven sharp placements.
    raw = np.array(row["pilot"])
    scale = np.array([18] * 5 + [162])
    A = f.lattice(raw, den, scale)
    E = np.diff(A, axis=0)
    assert det(E) == -288
    off = np.delete(E, 4, axis=1)
    assert np.all(off[2] == off[3]) and np.any(off[2])
    minor = det(np.delete(off, 3, axis=0))
    assert abs(minor) == 16
    # Project on the three previously measured field references AB, BC, DE.
    # No aperture has access to the other team's raw readings.
    R = E[[1, 2, 4], :4]
    gain = np.max(abs(R), axis=0)
    assert np.array_equal(gain, [1, 2, 2, 2])
    products = A[:, :4] @ (R // gain).T
    B = R @ (R // gain).T
    assert np.array_equal(B, 2 * np.eye(3, dtype=int) + 1)
    x = (products - products[1]) @ (5 * np.eye(3, dtype=int) - 1)
    assert np.all(x % 2 == 0)
    x = x // 2
    assert np.array_equal(x @ B, 5 * (products - products[1]))
    pts = x / 5
    D0 = pts @ (B / 2) @ pts.T
    D = np.diag(D0)[:, None] + np.diag(D0)[None, :] - 2 * D0
    # Retain the whole four-tap response as a competing range calibration.
    # Compare in the same AB units so an overall scale cancels.
    diff = A[:, None, :4] - A[None, :, :4]
    full = (diff**2 // gain).sum(-1) / 2
    excess = np.array([1, 0, 0, 0, 0, 0, -1])
    np.testing.assert_allclose(
        full - D, (excess[:, None] - excess) ** 2 / 5, atol=1e-12
    )
    assert np.linalg.matrix_rank(E[:, :4]) == 4
    frame = f.frame(D, [1, 2, 3, 5] if h == "P" else [5, 4, 2, 1])
    # The coordinates are in an oblique basis. Verify seven independent
    # quadratic columns and solve for every raw detector exactly.
    Z = np.column_stack(
        [np.ones(7, int), x]
        + [x[:, i] * x[:, j] for i, j in combinations_with_replacement(range(3), 2)]
    )
    index = next(cols for cols in combinations(range(10), 7) if det(Z[:, cols]))
    M = fmpz_mat(Z[:, index].tolist())
    W = fmpz_mat(A.tolist())
    beta = M.inv() * W
    assert M * beta == W
    # Three response coordinates can have arbitrary quadratic detectors.
    # The following planar cubic control reproduces every entry too.
    t = np.arange(7)
    flat = np.stack([t**j for j in range(7)], axis=1)
    assert det(flat)
    # Blind per-shot codes give the seven unmonitored distributions.
    lookup = {tuple(q): j for j, q in enumerate(raw)}
    assert len(lookup) == 7 and len({tuple(q[:4]) for q in raw}) == 7
    counts = np.zeros((7, 7), int)
    for k, hist in enumerate(row["releases"]):
        for y, n in hist:
            counts[k, lookup[tuple(y)]] += n
    assert np.all(counts.sum(1) == shots)
    freq = counts / shots
    # Each entrywise error <= eps, hence spectral error <= 7 eps.
    lower = bound(counts, shots)
    assert lower - 7 * eps > 0.006
    avg = freq @ frame
    err = eps * np.linalg.norm(np.ptp(frame, axis=0))
    floor = np.linalg.svd(avg[1:] - avg[:1], compute_uv=False)[-1] - 2 * sqrt(6) * err
    assert floor > 0
    return {
        "scaled": A.tolist(),
        "det": det(E),
        "off_path_minor": minor,
        "basis_fifths": x.tolist(),
        "ranges_squared": D.tolist(),
        "whole_tap_squared": full.tolist(),
        "XA_to_AB": [sqrt(T[0, 1] / T[1, 2]) for T in (D, full)],
        "position": frame.tolist(),
        "quadratic_columns": list(index),
        "quadratic_det": int(M.det()),
        "coefficients": [str(x) for x in beta.entries()],
        "planar_cubic_det": det(flat),
        "counts": counts.tolist(),
        "position_means": avg.tolist(),
        "error_norm": float(err),
        "motion_singular_lower": float(floor),
        "frequency_singular_lower": lower - 7 * eps,
        "means_scaled": (freq @ A).tolist(),
        "counts_rank": 7 if det(counts) else None,
    }


def make():
    src = HERE / "strand_seven.json"
    s = json.loads(src.read_bytes())
    old = json.loads((HERE / "field_positions.json").read_bytes())
    assert (
        s["chart"]
        == digest(HERE / "strand_chart.json")
        == old["inputs"]["strand_chart.json"]
    )
    assert (
        s["manifest_sha256"] == old["source"]["manifest_sha256"]
        and s["guide"][1:6] == old["guide"]
    )
    e = sqrt(log(2 * 140 / 0.001) / (2 * s["shots"])) + 1e-10
    panels = {h: panel(row, s["den"], s["shots"], h, e) for h, row in s["arms"].items()}
    for h, row in panels.items():
        np.testing.assert_allclose(
            np.array(row["ranges_squared"])[1:6, 1:6],
            old["panels"][h]["squared_distances"],
            atol=1e-12,
        )
    P, Q = panels.values()
    a, b = [np.array(p["position"]) for p in (P, Q)]
    x, y = [(v - v[1])[[2, 3, 5]] for v in [a, b]]
    U = np.linalg.solve(x, y)
    delta = b[1] - a[1] @ U
    np.testing.assert_allclose(U.T @ U, np.eye(3), atol=1e-12)
    np.testing.assert_allclose(a @ U + delta, b, atol=1e-12)
    err = np.linalg.norm(
        np.array(P["position_means"]) @ U + delta - Q["position_means"], axis=1
    )
    assert max(err) < P["error_norm"] + Q["error_norm"]
    # On the original colour plane, the early contrast is exactly quadratic.
    k = np.arange(5)
    assert ((k % 2) * (2 - k)).tolist() == [0, 1, 0, -1, 0]
    return {
        "source": old["source"],
        "guide": s["guide"],
        "inputs": {p.name: digest(p) for p in [src, HERE / "field_positions.json"]},
        "scope": "2a to 2b. Static fields, six fixed quadratic readings of position or their averages. First four channels projected onto three shared pilot directions. Release stops are ordered by local completion only.",
        "shots": s["shots"],
        "eps": e,
        "simultaneous_failure": 0.001,
        "panels": panels,
        "orthogonal": U.tolist(),
        "translation": delta.tolist(),
        "max_held_site_mismatch": float(
            np.max(np.linalg.norm(a @ U + delta - b, axis=1))
        ),
        "max_mean_mismatch": float(err.max()),
    }


if __name__ == "__main__":
    print(json.dumps(make(), indent=1, allow_nan=False))
