"""Predict three global lines and their directions from constrained responses."""

import argparse
from hashlib import sha256
import json
from math import pi, sqrt
from pathlib import Path

import numpy as np
from scipy import sparse
from scipy.linalg import eigh, eigvalsh
from scipy.optimize import brentq

from .. import read, sky

HERE = Path(__file__).resolve().parent
OUT = HERE / "record.json"
PRIOR = HERE.parents[1] / "light_area" / "collective" / "record.json"
LONG = HERE.parent / "record.json"


def acquire(level, kind):
    """Two local rim readings per face, using the original calibration."""
    c, g, screen, _ = read.source.sphere(level, kind)
    corners = sky.corners(c, g)
    y = np.hstack(
        [
            read.launch(screen, list(range(i, min(i + 128, c.faces))), 2, 1 / 3)
            for i in range(0, c.faces, 128)
        ]
    )
    k = 2 * read.calibrate(screen.curl, *y)
    # Use the inferred inverse wave coefficients as masses.
    m = 1 / k
    np.testing.assert_allclose(m, 1.5 * np.bincount(corners.ravel()), rtol=1e-11)
    gram = screen.curl.T @ screen.curl
    q = sparse.diags(np.sqrt(k))
    return corners, m, q @ gram @ q, gram


def combine(full, registered):
    f, m, L, F = full
    g, n, R, G = registered
    # Recover the quotient map in the native corner order.
    merged = np.empty(len(m), int)
    merged[f] = g
    assert np.array_equal(merged[f], g)
    lump = sparse.csr_matrix(
        (np.ones(len(m)), (np.arange(len(m)), merged)), shape=(len(m), len(n))
    )
    np.testing.assert_allclose(lump.T @ m, n, rtol=1e-11)
    assert (lump.T @ F @ lump - G).nnz == 0
    J = sparse.diags(np.sqrt(m)) @ lump @ sparse.diags(1 / np.sqrt(n))
    assert sparse.linalg.norm(J.T @ J - sparse.eye(len(n))) < 1e-10
    assert sparse.linalg.norm(J.T @ L @ J - R) < 1e-10
    return J


def low(L):
    # Retain the entire second band on the fully enrolled chart.
    val, U = sparse.linalg.eigsh(
        L, k=10, sigma=-1e-6, v0=np.random.default_rng(0).standard_normal(L.shape[0])
    )
    assert abs(val[0]) < 1e-10 and val[1] > 0 and val[4] > val[3]
    assert np.linalg.norm(L @ U - U * val) < 1e-10
    np.testing.assert_allclose(U.T @ U, np.eye(10), atol=1e-10)
    return val, U


def transfer(R, n, B, gap, shift):
    constant = np.sqrt(n / n.sum())[:, None]
    constraint = np.column_stack([B, constant])
    saddle = sparse.bmat(
        [[R - shift * sparse.eye(len(n)), constraint], [constraint.T, None]],
        format="csc",
    )
    rhs = np.zeros((len(n) + 4, 3))
    rhs[-4:-1] = np.eye(3)
    solution = sparse.linalg.spsolve(saddle, rhs)
    assert np.linalg.norm(saddle @ solution - rhs) < 1e-10
    Y = solution[:-4]
    np.testing.assert_allclose(constraint.T @ Y, rhs[-4:], atol=1e-10)
    A = Y.T @ Y
    K = Y.T @ (R @ Y)
    vals = eigvalsh(A)
    assert vals[0] >= 1 - 1e-10
    delta = max(0, 1 - 1 / vals[-1])
    upper, rot = eigh(K, A)
    Z = Y @ rot
    np.testing.assert_allclose(Z.T @ Z, np.eye(3), atol=1e-10)
    assert max(upper[-1], shift) < gap

    def correction(t):
        return t + delta * (t - shift) ** 2 / (gap - t)

    assert correction(0) < upper[0]
    lower = np.array(
        [brentq(lambda t: correction(t) - r, 0, r, xtol=1e-16) for r in upper]
    )
    leakage = sum(upper - lower) / (gap - upper[-1])
    assert 0 <= leakage < 1
    rms = sqrt(2 * leakage / (3 * (1 + sqrt(1 - leakage))))
    return Z, dict(
        shift=shift,
        delta=delta,
        lower=lower,
        upper=upper,
        relative_width=upper / lower - 1,
        weighted_rms_bound=rms,
    )


def geometry(Z, n, labels):
    lengths = np.linalg.norm(Z, axis=1)
    assert min(lengths) > 0
    directions = Z / lengths[:, None]
    result = sky.inspect(directions, labels)
    return dict(
        degree=result["degree"],
        reversed=result["minority_owners"],
        min_length=min(lengths * np.sqrt(n.sum() / (3 * n))),
    )


def experiment(level, prior, record):
    full = acquire(level, "full")
    registered = acquire(level, "registered")
    J = combine(full, registered)
    lab, n, R, _ = registered
    N = len(lab)
    reference, U = low(full[2])
    B = J.T @ U[:, 1:4]
    gap = reference[4]
    mu = 8 * pi / (N * prior)
    # These two solves use no registered frequencies or directions.
    _, static = transfer(R, n, B, gap, 0)
    Z, shifted = transfer(R, n, B, gap, mu)
    shape = geometry(Z, n, lab)
    lower = shifted["lower"]
    upper = shifted["upper"]
    assert np.all(lower[1:] > upper[:-1])
    # Compare only after the variational calculation.
    observed, V = low(R)
    lines = observed[1:4]
    assert observed[4] > gap - 1e-10
    for estimate in (static, shifted):
        assert np.all(estimate["lower"] <= lines + 1e-11)
        assert np.all(estimate["upper"] >= lines - 1e-11)
    p, _, q = np.linalg.svd(Z.T @ V[:, 1:4])
    error = np.linalg.norm(Z @ p @ q - V[:, 1:4]) / sqrt(3)
    assert error <= shifted["weighted_rms_bound"]
    bins = next(
        bank["comparisons"][-1]["bins"]
        for bank in record["banks"]
        if bank["name"] == f"level{level}-seed{record['seed']}"
        and abs(bank["step"] - 1 / 3) < 1e-8
    )

    def bin_number(t):
        return np.arccos(1 - t / 2) * read.LONG / (2 * pi)

    assert len(bins) == 3
    assert np.all(abs(bin_number(lower) - bins) < 0.5)
    assert np.all(abs(bin_number(upper) - bins) < 0.5)
    assert np.all(abs(bin_number(mu) - np.array(bins)) > 1)
    return dict(
        level=level,
        owners=N,
        registered_faces=len(n),
        reference_faces=len(full[1]),
        fourth_floor=gap,
        static=static,
        shifted=shifted,
        predicted_sky=shape,
        peak_bin_bounds=np.stack([bin_number(lower), bin_number(upper)], axis=1),
        recorded_bins=bins,
        checked_lines=lines,
        measured_sky=geometry(V[:, 1:4], n, lab),
        weighted_rms_error=error,
        equivalent_area=[8 * pi / (N * x.mean()) for x in (upper, lower)],
        common_line_minimum_error=(lower[2] - upper[0]) / (lower[2] + upper[0]),
    )


def run():
    source = read.checks()
    prior = json.loads(PRIOR.read_bytes())
    record = json.loads(LONG.read_bytes())
    assert prior["release"] == source["release"]
    assert record["manifest"] == source["manifest"]
    p, q = prior["windows"][-1]["area_billionths"]
    assert q - p <= 2
    return read.portable(
        dict(
            **source,
            manifest_202=prior["manifests"],
            area_sha256=sha256(PRIOR.read_bytes()).hexdigest(),
            lines_sha256=sha256(LONG.read_bytes()).hexdigest(),
            prior=p * 1e-9,
            panels=[experiment(level, p * 1e-9, record) for level in (3, 4)],
        )
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        raise SystemExit("Run with assertions")
    data = run()
    if args.write:
        OUT.write_text(json.dumps(data, indent=2, allow_nan=False) + "\n")
    else:
        read.check(json.loads(OUT.read_bytes()), data)
