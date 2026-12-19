"""Conditional transaction entropy and the untouched next electric readings."""

from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from scipy.optimize import brentq
from scipy.sparse import csc_matrix
from scipy.sparse.linalg import splu
from scipy.stats import chi2, ncx2, norm

from ...chime import memory, sphere
from .. import run, window

HERE = Path(__file__).parent
ALPHA = 0.01 / 12
PLAN = "4a6a74949a9ae22094c0a951b93183887142589b232455034ec64fbfb59043b4"
PHASE = "714ea93a2db0c634e094a4f63755c858c98cccd6345f6371693028b787afee9f"
VIEW = "f9672d9152f563a78df9ef614ac612cb1b8396c4702977d32ef96b0c4e22e373"


def transactions(info, tape):
    """Match both endpoint words for each edge with a next opening."""
    n = len(info["faces"])
    lab = tape["lab"][:-1]
    code = sphere._codes(info).reshape(n, -1, 3)[:, : len(lab)].transpose(1, 0, 2)
    sides = memory.chart(info)[2]
    a, b = np.argsort(sides.ravel(), kind="stable").reshape(-1, 2).T // 3
    t = np.arange(len(lab))[:, None]

    def read(i, j):
        match = lab[:, i] == j[:, None]
        if not (match.sum(2) == 1).all():
            raise ValueError("unmatched appointment")
        k = match.argmax(2)
        return k, code[t, i, k].astype(int)

    left, x = read(a, b)
    right, y = read(b, a)
    old, peer, new, other = (x // f % 3 for f in (27, 9, 3, 1))
    np.testing.assert_array_equal(y, 27 * peer + 9 * old + 3 * other + new)
    total = old + peer
    win = tape["lo"][:-1] > tape["hi"][:-1]
    np.testing.assert_array_equal(new, total // 2 + (total % 2) * win)
    np.testing.assert_array_equal(new + other, total)

    last = (left == 2) & (right == 2)
    fork = left + right == 3
    j, e = np.where((t >= 1) & (total % 2 == 1) & (last | fork))
    h = np.where(left[j, e] == 1, a[e], b[e])
    third = lab[j, h, 2]
    z = code[j, h, 2] // 9 % 3
    low = total[j, e] // 2
    valid = (lab[j, third, 2] == h) & ((z == low) | (z == low + 1))
    plus_quiet = z == low + (h == a[e])
    r = np.where(last[j, e], 0, 1 - 2 * plus_quiet)
    keep = last[j, e] | valid
    rows = np.column_stack((j + 1, e, total[j, e], new[j, e] - other[j, e], r))
    return rows[keep], (a, b), new - old


def comparison(ss, df, two=False):
    if df <= 0:
        return dict(df=0, reject=False)
    lo = chi2.ppf(ALPHA / 2, df) if two else 0.0
    hi = chi2.isf(ALPHA / 2 if two else ALPHA, df)
    return dict(
        df=int(df),
        statistic=float(ss),
        limits=[float(lo), float(hi)],
        reject=bool(ss < lo or ss > hi),
    )


def gauss(ends, gain, meter):
    """Squared norm of the gradient part via the grounded graph Laplacian."""
    a, b = ends
    m = len(a)
    d = csc_matrix(
        (
            np.tile([1, -1], m),
            (np.stack([a, b], axis=1).ravel(), np.arange(m).repeat(2)),
        ),
        shape=(2 * m // 3, m),
        dtype=float,
    )[:-1]
    solve = splu((d @ d.T).tocsc()).solve

    def score(y, two):
        rhs = d @ y.T
        energy = sum(x @ solve(x) for x in rhs.T)
        return comparison(energy / 3, rhs.size, two)

    return dict(
        calibration=score(meter - gain.cumsum(0), True),
        omission=score(meter, False),
    )


def residual(z, df):
    """Invert the same upper-tail test for the needed RMS cost correction."""
    result = comparison(z @ z / 3, df)
    cost = 0.0
    if result["reject"]:
        x = result["statistic"]
        nc = brentq(lambda u: ncx2.sf(x, df, u) - ALPHA, 0, 2 * x)
        cost = float(np.sqrt(nc / (12 * len(z))))
    return dict(**result, rms_cost_lower=cost)


def slopes(rows, meter):
    label, edge, total, sign, r = rows.T
    x = meter[label - 1, edge] - sign / 2
    n = int(r @ r)
    out = dict(last=residual(x[r == 0], len(r) - n))
    if n:
        beta = r @ x / n
        radius = norm.isf(ALPHA / 2) * np.sqrt(3 / n)
        a = (x - beta * r)[r != 0]
        out.update(
            child=residual(a, n - 1),
            beta=float(beta),
            interval=[float(beta - radius), float(beta + radius)],
        )
    _, index = np.unique(2 * edge + total // 2, return_inverse=True)
    counts = np.bincount(index)

    def center(y):
        return y - (np.bincount(index, weights=y) / counts)[index]

    z, w = center(x), center(r)
    df = len(index) - len(counts)
    if w @ w > 0:
        z -= w * ((w @ z) / (w @ w))
        df -= 1
    out.update(groups=len(counts), offsets=residual(z, df))
    return out


def measure(info, tape):
    rows, ends, gain = transactions(info, tape)
    meter = (tape["lo"][1:] + tape["hi"][1:]) / 2
    result = gauss(ends, gain, meter)
    for r, name in [(0, "last"), (1, "plus_exposed"), (-1, "minus_exposed")]:
        sample = rows[rows[:, 4] == r]
        result[name + "_sample"] = dict(
            count=len(sample),
            plus=int((sample[:, 3] == 1).sum()),
            first=sample[:1].tolist(),
        )
    return dict(
        labels=len(gain),
        records=info["records_sha256"],
        rows_sha256=sha256(rows.astype("<i4").tobytes()).hexdigest(),
        **result,
        **slopes(rows, meter),
    )


def audit():
    root = run.HERE / "phase"
    for file, digest in [
        (HERE / "PLAN.md", PLAN),
        (root / "manifest.json", PHASE),
        (window.VIEW / "hashes.json", VIEW),
    ]:
        if run.booking.digest(file) != digest:
            raise ValueError(f"changed input {file.name}")
    left = measure(*run.receive("L3-1503001", 0, root)[:2])
    right = measure(*run.receive("L3-1503001", 1279, root)[:2])
    if left != right:
        raise ValueError("different deliveries")
    view = measure(*window.read()[:2])
    return dict(
        plan=PLAN,
        phase_manifest=PHASE,
        confirm_hashes=VIEW,
        per_test=ALPHA,
        cases={"1503001": left, "1513001": view},
    )


if __name__ == "__main__":
    print(json.dumps(audit(), indent=1, allow_nan=False))
