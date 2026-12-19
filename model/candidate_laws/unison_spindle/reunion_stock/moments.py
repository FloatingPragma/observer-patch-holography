"""Identify local entropy derivatives from cubic and quartic detector correlations."""

from itertools import combinations
import json

from flint import arb, arb_mat, ctx
import numpy as np
from scipy.stats.qmc import Halton

from . import read, interval


def system(D, g):
    """Choose fixed evaluation directions. No simulated readings enter this algebra."""
    D = np.array(D, dtype=float)
    n, k = D.shape
    _, sing, v = np.linalg.svd(D, full_matrices=False)
    transform = v.T / sing
    factor = np.linalg.norm(D @ transform, axis=1)
    F = (D @ transform) / factor[:, None]
    pairs = list(combinations(np.flatnonzero(g), 2))
    length = n * k + len(pairs)
    Z = 2 * Halton(k, scramble=False).random(length + 16)[16:] - 1
    values = Z @ F.T
    cubic = (F @ F.T) ** 3
    fourth = np.column_stack(
        (
            (values[:, :, None] ** 3 * Z[:, None, :]).reshape(length, -1),
            np.array([(values[:, i] * values[:, j]) ** 2 for i, j in pairs]).T,
        )
    )
    return transform, factor, F, Z, pairs, cubic, fourth


def verify(mat, approx):
    """An interval infinity norm below one makes the square matrix invertible."""
    n = len(approx)
    B = np.linalg.inv(approx)
    left = arb_mat(B.tolist()) * mat
    norm = max(
        sum(abs(left[i, j] - int(i == j)) for j in range(n)).upper() for i in range(n)
    )
    if not norm < 1:
        raise ArithmeticError("inverse verification failed")
    return dict(
        size=n, error=float(norm), inverse_norm=float(np.linalg.norm(B, np.inf))
    )


def ranks(D, g):
    transform, factor, F, Z, pairs, cubic, fourth = system(D, g)
    proj = arb_mat(D) * arb_mat(transform.tolist())
    n, k = F.shape
    rows = arb_mat(
        [[proj[i, j] / arb(float(factor[i])) for j in range(k)] for i in range(n)]
    )
    a = arb_mat(F.tolist()) * rows.transpose()
    three = verify(arb_mat([[a[i, j] ** 3 for j in range(n)] for i in range(n)]), cubic)
    y = arb_mat(Z.tolist()) * rows.transpose()
    values = []
    for r, z in enumerate(Z):
        power = [y[r, j] ** 3 for j in range(n)]
        coords = [arb(float(b)) for b in z]
        values.append(
            [p * c for p in power for c in coords]
            + [(y[r, int(i)] * y[r, int(j)]) ** 2 for i, j in pairs]
        )
    four = verify(arb_mat(values), fourth)
    return dict(n=n, width=k, pairs=len(pairs), third=three, fourth=four)


def run(data, extra, large):
    root = read.HERE
    cuts = json.loads((root / "response.json").read_bytes())
    frames = json.loads((root / "calibration.json").read_bytes())
    report = {}
    with ctx.workprec(192):
        for job in read.jobs(data, extra, large):
            key = job[1]
            if key not in cuts:
                continue
            _, info, tape = read.extract(job)
            m = read.reader.layout(info)
            book = read.words(info, m)
            forecast = interval.field(m, tape, book[:, :, 2] - book[:, :, 0])
            cut = cuts[key]
            selected = key.startswith("L3")
            indices = cut["disjoint"] if selected else list(range(len(cut["choices"])))
            _, (E, B, _) = interval.projection(
                info, frames[key], cut["choices"], (forecast,)
            )
            D = [E[j][:8] + (B[j][:8] if selected else []) for j in indices]
            g = [
                cut["choices"][j]["like"][0] - cut["choices"][j]["like"][1]
                for j in indices
            ]
            report[key] = ranks(D, g)
            print(key, report[key], flush=True)
    if report.keys() != cuts.keys():
        raise ValueError("missing cut")
    return report


if __name__ == "__main__":
    result = run(**vars(read.parser().parse_args()))
    (read.HERE / "moments.json").write_text(
        json.dumps(result, indent=1, allow_nan=False) + "\n"
    )
