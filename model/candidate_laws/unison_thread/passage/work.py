"""What part of a quadratic field cost is seen by the released hands?"""

from math import fsum, sqrt
import json
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import splu

from ...unison_shuttle.cycles.paths import arrangements
from . import phase, read, settle

HERE = settle.HERE
C = 5 / 18


def kernels(info, tape, rows):
    mesh, _, _, a, _, x = arrangements(info, tape["lab"])
    n = mesh.n
    t, e = a[:-1].shape
    pairs = mesh.pair
    d = coo_matrix(
        (np.tile([1.0, -1.0], e), (pairs.ravel(), np.repeat(np.arange(e), 2))),
        shape=(n, e),
    ).tocsr()[:-1]
    factor = splu((d @ d.T).tocsc())
    src = (x[:-1] - a[:-1]).cumsum(0)
    pred = (d.T @ factor.solve(d @ src.T)).T
    # Compute a single unit source column for each relevant home.
    visits = np.empty((t, len(rows)), int)
    final = np.array([r["j"] for r in rows])
    for i, r in enumerate(rows):
        if r["closes"][-1] != r["j"] or r["t"] != len(r["closes"]) - 1:
            raise ValueError("wrong release")
        visits[:, i] = r["j"]
        visits[: r["t"] - 1, i] = r["closes"][1:-1]
    # Each difference in the solved table has zero total source.
    sites, inverse = np.unique(np.r_[visits.ravel(), final], return_inverse=True)
    cols = (np.arange(n - 1)[:, None] == sites[None, :]).astype(float)
    field = d.T @ factor.solve(cols)
    start = inverse[: visits.size].reshape(visits.shape)
    finish = inverse[visits.size :]
    k = (field[:, start] - field[:, None, finish]).transpose(1, 0, 2).reshape(t * e, -1)
    return k, pred.ravel()


def offset_control(k, x, y, steps):
    """Project both sides away from every static edge profile."""

    def center(value):
        array = value.reshape(steps, -1, *value.shape[1:])
        return (array - array.mean(0)).reshape(value.shape)

    k, x = center(k), center(x)
    gram = k.T @ k
    v = k @ np.linalg.lstsq(gram, k.T @ x, rcond=1e-11)[0]
    if (
        np.linalg.norm(k.T @ (x - v)) > 1e-7
        or np.linalg.norm(v.reshape(steps, -1).sum(0)) > 1e-7
    ):
        raise ArithmeticError("static offset")
    return dict(norm2=float(v @ v), inner=float(v @ y), all2=float(x @ x))


def independent(k, x, y, v, steps):
    """Remove the previous meter gain direction within the path span."""
    matrix = x.reshape(steps, -1)
    z = (matrix - matrix.mean(0)).ravel()
    w = k @ np.linalg.lstsq(k.T @ k, k.T @ z, rcond=1e-11)[0]
    u = v - w * ((v @ w) / (w @ w))
    if max(abs(u @ z), abs(u @ (x - u))) > 1e-7:
        raise ArithmeticError("calibration leak")
    return dict(norm2=float(u @ u), inner=float(u @ y), all2=float(x @ x))


def extract(name):
    from . import work_check

    info, tape, _ = settle.read(name, phase.ROOT, True)
    rows = read.select(info, tape["lab"])
    k, x = kernels(info, tape, rows)
    gram = k.T @ k
    pred = k.T @ x
    vals, vecs = np.linalg.eigh(gram)
    use = vals > max(vals) * 1e-11
    coefficient = vecs[:, use] @ ((vecs[:, use].T @ pred) / vals[use])
    v = k @ coefficient
    length = float(np.linalg.norm(v))
    if not length > 0 or np.linalg.norm(k.T @ (x - v)) > 1e-7:
        raise ValueError("unresolved projection")
    # Actual averages enter only after defining the path combination.
    y = (tape["lo"][1:] + tape["hi"][1:]).ravel() / 2
    measured = k.T @ y
    comparison = work_check.check(info, tape, rows)
    max_error = 0.0
    for output, ref in zip((gram, pred, measured), comparison, strict=True):
        max_error = max(max_error, float(np.max(abs(output - ref))))
    _, _, angle, _ = phase.exposure(info, tape)
    physical = np.array([phase.angles(r, angle)[0] for r in rows])
    error = float(np.max(abs(physical - C * pred)))
    if (
        max(
            max_error,
            error,
            abs(length**2 - coefficient @ pred),
            abs(coefficient @ measured - v @ y),
        )
        > 1e-7
    ):
        raise ArithmeticError("failed cross-check")
    sigma = np.sqrt(3 * np.diag(gram))
    readings = []
    for i, r in enumerate(rows):
        readings.append(
            dict(
                origin=r["origin"],
                t=r["t"],
                j=r["j"],
                predicted=float(C * pred[i]),
                measured=float(C * measured[i]),
                error=float(C * sigma[i]),
                weight=float(coefficient[i]),
                expected_snr=float(abs(pred[i]) / sigma[i]) if sigma[i] else 0.0,
            )
        )
    return dict(
        n=len(rows),
        rank=int(sum(use)),
        norm2=length**2,
        inner=float(v @ y),
        all2=float(x @ x),
        offset=offset_control(k, x, y, len(tape["lab"]) - 1),
        independent=independent(k, x, y, v, len(tape["lab"]) - 1),
        disagreement=max_error,
        phase_error=error,
        readings=readings,
    )


def contrast(group):
    total = fsum(g["all2"] for g in group)
    norm = sqrt(fsum(g["norm2"] for g in group))
    mean = fsum(g["inner"] for g in group) / norm
    return dict(
        expected=norm,
        observed=mean,
        se=sqrt(3),
        residual=(mean - norm) / sqrt(3),
        retained=norm**2 / total,
        unit_cost=total / 12,
        lower=max(0.0, mean - 5 * sqrt(3)) ** 2 / 12,
    )


def summarize(group):
    best = max(
        (r for g in group for r in g["readings"]), key=lambda r: r["expected_snr"]
    )
    return dict(
        n=sum(g["n"] for g in group),
        rank=sum(g["rank"] for g in group),
        **contrast(group),
        individual=best,
        offset=contrast([g["offset"] for g in group]),
        independent=contrast([g["independent"] for g in group]),
    )


def report():
    data = {k: extract(k) for k in settle.cases(phase.ROOT, True)}
    return dict(
        view=settle.digest(phase.ROOT / "hashes.json"),
        plan=settle.digest(HERE / "WORK_PLAN.md"),
        panels={
            level: summarize([v for k, v in data.items() if k.startswith(level)])
            for level in ("L3", "L2")
        },
        starts={k: summarize([v]) for k, v in data.items()},
        data=data,
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=1, allow_nan=False))
