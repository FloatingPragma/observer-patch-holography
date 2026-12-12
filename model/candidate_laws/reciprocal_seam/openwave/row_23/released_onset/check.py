"""Audit the coupled readings in real seam coordinates on the archived sphere."""

import argparse
from itertools import product
import json
from pathlib import Path
import numpy as np
from scipy.linalg import sqrtm

from ..pair_response import measure as native
from . import compare


def audit(ldc, manifest):
    field, pairs, meta = native.preparation(ldc.resolve(), manifest)
    assert meta["manifest_sha256"] == compare.p.MANIFEST
    C = field.chart.C.toarray().astype(float)
    A = field.chart.area.astype(float)
    # Coordinates x=A^1/2 q, p=A^1/2 B. The conserved radiation form
    # is diagonal in x and the symmetrically shifted momentum.
    D = C / np.sqrt(A)
    M = D.T @ D
    unit = np.sqrt(A / A.sum())
    static = np.outer(unit, unit)
    W = sqrtm(M - M @ M / 36 + static).real
    Winv = np.linalg.inv(W) - static
    W = W - static
    plus = np.linalg.solve(M + static, D.T)
    np.testing.assert_allclose(W @ W, M - M @ M / 36, atol=1e-11, rtol=0)
    np.testing.assert_allclose(D @ plus @ D, D, rtol=0, atol=1e-11)
    contacts = [p["seam"] for p in pairs]
    launch = np.eye(len(C))[:, contacts] * 3
    electric = launch.copy()
    magnetic = np.zeros((len(A), 3))
    integrated = np.zeros((3, 3))
    recorded, shots = compare.read()
    contrasts = []
    impulses = []
    progress = []
    charged = np.array(list(product([0, 1], repeat=3))).T
    for _ in range(compare.p.N + 1):
        x = plus @ (electric - launch)
        pi = np.sqrt(A)[:, None] * magnetic - M @ x / 6
        loss = np.diag(x.T @ W @ x + pi.T @ Winv @ pi) / 72
        # Each branch's action includes the static cross term with each spectator.
        energies = np.sum(charged * (integrated @ charged), axis=0)
        contrasts.append(np.exp(-loss))
        progress.append(energies)
        impulses.append(electric[contacts].copy())
        integrated += electric[contacts] / 36
        magnetic -= C.T @ electric / (3 * A[:, None])
        electric += C @ magnetic / 3
    np.testing.assert_allclose(impulses, shots, atol=1e-10, rtol=0)
    observed = np.array(progress)
    trial = np.empty_like(recorded)
    for i in range(3):
        r, t = [j for j in range(3) if j != i]
        for a, b in product((0, 1), repeat=2):
            bit = (a << (2 - r)) + (b << (2 - t))
            other = bit + (1 << (2 - i))
            trial[i, :, a + 2 * b] = np.array(contrasts)[:, i] * np.exp(
                -1j * (observed[:, other] - observed[:, bit])
            )
    np.testing.assert_allclose(trial, recorded, atol=1e-10, rtol=0)
    report = json.loads((compare.p.HERE / "comparison.json").read_bytes())
    # Different indexing from the producer. Keep the third charge unread.
    for row in report["transfers"]:
        j, i = ([1, 10, 25].index(n) for n in row["homes"])
        selector = np.array([a[j] for a in charged.T if a[i] == 0])
        # Alphabetical binary alternatives, opposite the column order of trial.
        selected = trial[i][:, [0, 2, 1, 3]].imag
        delta = selected @ (2 * selector - 1) / 8
        for s, y in zip(row["rates"], row["gain"], strict=True):
            g = compare.area(delta, s)
            assert g * y > 0 and abs(g - y) < 2e-8
    # Check both collar-coin terms in the independent native metadata.
    for source in meta["strict_columns"].values():
        columns = source["terms"]
        for term in columns:
            assert abs(term["amplitudeHalves"]) == 1
        assert sorted(abs(term["changeThirds"]) for term in columns) == [0, 0, 3, 3]
    return float(np.max(abs(trial - recorded)))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    parser = argparse.ArgumentParser()
    parser.add_argument("--ldc", type=Path, default=native.LDC)
    parser.add_argument("--archive-only", action="store_true")
    parser.add_argument("--manifest", type=Path, default=native.MANIFEST)
    opts = parser.parse_args()
    error = audit(opts.ldc, None if opts.archive_only else opts.manifest)
    print(
        f"Real-coordinate recurrence and six pulse comparisons verified. Max error {error:.3g}."
    )
