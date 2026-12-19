"""Audit all order tests at receiver 1279 through the electric balance contrasts.

Assume independent Gaussian meter errors after conditioning on opening
differences, the preparation and nonterminal closes. Those variables fix
the loads, stop and current. Conditional on them the block partitions and
both subspaces used for projection below are fixed. No hand outcomes or
nonterminal closing estimates enter the block observations.
"""

from hashlib import sha256
import json
from pathlib import Path
import sys

import numpy as np
from scipy.linalg import eigh, eigvalsh, qr, solve, svdvals
from scipy.special import gammaincc

from . import audit
from ..circulation import audit_l3, audit_repeat

HERE = Path(__file__).parent
ALPHA = 0.01 / (2 * 7 * 5)
LENGTHS = (4, 8, 16, 32, 64)
COUPLED = ((1, 3), (1, 8), (1, 15))
SCALAR = ((1, 3), (4, 8), (9, 11), (12, 15))


def compress(y, h, variance):
    """Discard exactly the balance violations, retaining L+1 outputs per mode.

    In one rotated channel whiten the opening and force by their own
    standard deviations. On the true readings, sqrt(3) times a difference
    of whitened openings minus sqrt(variance) times a whitened force is the
    input. This component belongs to the nuisance columns across blocks.
    Project it off in output space without constructing a transfer basis.
    """
    length = y.shape[1]
    unit = np.eye(length)
    constraints = np.column_stack(
        (np.sqrt(3) * np.diff(unit, axis=0), -np.sqrt(variance) * unit[:-1])
    )
    normal = constraints @ constraints.T
    # Positive definite even for equal consecutive opening means.
    assert np.min(eigvalsh(normal)) > 0
    raw = np.column_stack((y / np.sqrt(3), h / np.sqrt(variance)))
    error = raw @ constraints.T
    np.testing.assert_allclose(
        error, np.diff(y, axis=1) - h[:, :-1], rtol=1e-10, atol=1e-10
    )
    clean = raw - solve(normal, error.T, assume_a="pos").T @ constraints
    np.testing.assert_allclose(clean @ constraints.T, 0, atol=1e-9)
    return clean


def check_block(length, repeated, signals, variances, record):
    y, h, j = signals
    width = y.shape[1]
    blocks = len(y) // length
    rows = blocks * (width if repeated else 1)
    rank = 1 if repeated else width
    offsets = np.tile(np.eye(width if repeated else 1), (blocks, 1))
    assert record["length"] == length and record["block_rows"] == rows

    def split(a):
        # Block-major ordering keeps successive scalar channels adjacent.
        b = a[: blocks * length].reshape(blocks, length, width)
        return b.transpose(0, 2, 1).reshape(rows, rank, length)

    J = split(j)
    X = np.column_stack((offsets, J.reshape(rows, -1)))
    if rows <= X.shape[1]:
        assert record["skip"] == "too few blocks for input columns"
        assert record["lower"] == 0
        return 0
    # Check full nuisance rank independently of the original SVD truncation.
    Q, R, _ = qr(X, mode="economic", pivoting=True)
    singular = svdvals(R)
    assert singular[-1] > 1e-9 * singular[0]
    removed = X.shape[1]
    remaining = rows - removed
    columns = (length + 1) * rank
    assert record["removed"] == removed
    assert record["remaining"] == remaining and record["columns"] == columns
    np.testing.assert_allclose(Q @ (Q.T @ X), X, atol=1e-10, rtol=1e-10)

    Y, H = split(y), split(h)
    clean = np.column_stack(
        [compress(Y[:, i], H[:, i], variances[i]) for i in range(rank)]
    )
    clean -= Q @ (Q.T @ clean)
    # Work with the smaller Gram matrix, keeping the known nonzero subspace.
    gram = clean.T @ clean if clean.shape[1] < rows else clean @ clean.T
    spectrum = eigvalsh(gram)[::-1]
    size = min(remaining, columns)
    assert spectrum[size - 1] > 0
    np.testing.assert_allclose(spectrum[size:], 0, atol=1e-7)

    # Under order d, projection off a fixed true d-space on the shorter
    # axis leaves pure whitened noise. Its residual squared norm has the
    # displayed chi-square law. The best residual can only be smaller.
    lower = size
    expected = []
    for d in range(size):
        power = float(sum(spectrum[d:size]))
        df = (
            (remaining - d) * columns
            if remaining < columns
            else (columns - d) * remaining
        )
        tail = gammaincc(df / 2, power / 2)
        expected.append((d, df, power, tail))
        if tail >= ALPHA:
            lower = d
            break
    assert record["lower"] == lower
    for row, (d, df, power, tail) in zip(record["checks"], expected, strict=True):
        assert row["d"] == d and row["df"] == df
        np.testing.assert_allclose(row["power"], power, rtol=1e-9, atol=1e-8)
        np.testing.assert_allclose(row["tail"], tail, rtol=1e-6, atol=1e-280)
    return lower


def check(info, tape, report):
    lam, cov, _, y, h, j, _ = audit.survey(info, tape)
    assert len(y) == len(h) == len(j) == info["passes"] - 31
    expected = [(False, band) for band in COUPLED] + [(True, band) for band in SCALAR]
    results = []
    for row, (repeated, (lo, hi)) in zip(report, expected, strict=True):
        assert row["scalar"] == repeated and row["modes"] == [lo, hi]
        band = slice(lo - 1, hi)
        variance, rotation = eigh(cov[band, band])
        assert variance.min() > 0
        if repeated:
            # The stacked block rows have independent errors of the same
            # scale only if the force covariance is scalar on this band.
            assert np.ptp(lam[band]) < 1e-11
            np.testing.assert_allclose(
                cov[band, band],
                np.eye(hi - lo + 1) * variance.mean(),
                atol=1e-12,
                rtol=1e-11,
            )
            variance = np.array([variance.mean()])
        signals = tuple(t[:, band] @ rotation for t in (y, h, j))
        bounds = [
            check_block(length, repeated, signals, variance, panel)
            for length, panel in zip(LENGTHS, row["panels"], strict=True)
        ]
        assert row["lower"] == max(bounds)
        results.append(max(bounds))
    return results


def run(long_root, short_root):
    report = json.loads((HERE / "order.json").read_bytes())
    assert report["plan"] == sha256((HERE / "ORDER_PLAN.md").read_bytes()).hexdigest()
    assert report["alpha"] == ALPHA
    for name, root in (("long", long_root), ("short", short_root)):
        assert (
            report[name + "_digest"]
            == sha256((root / "manifest.json").read_bytes()).hexdigest()
        )
    first = check(*audit_l3.delivered(long_root)[:2], report["long"])
    repeat = json.loads((audit_repeat.HERE / "replicate.json").read_bytes())
    second = check(*audit_repeat.inbox(short_root, repeat)[:2], report["short"])
    for name, bounds in (("717002", first), ("818010", second)):
        print(name, "coupled", bounds[:3], "scalar", bounds[3:])
    print("Receiver 1279 verified all 70 order comparisons, including skips")


if __name__ == "__main__":
    run(*map(Path, sys.argv[1:]))
