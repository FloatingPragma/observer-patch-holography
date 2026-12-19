"""Dipole and quadrupole contrasts on the next openings of delivered L3 surveys."""

from hashlib import sha256
import json
from pathlib import Path
import sys

import numpy as np
from scipy.stats import chi2, norm

from ...unison.round_screen.geometry import chart
from ...unison_loom import reader
from ..transit import surveys
from .survey import HERE, SEEDS, load

ALPHA = 0.01 / 90


def detector(faces):
    u = chart(faces).xyz[np.asarray(faces)].sum(1)
    u /= np.linalg.norm(u, axis=1, keepdims=True)
    x, y, z = u.T
    q = np.column_stack(
        [
            np.sqrt(3) / 2 * (x * x - y * y),
            (3 * z * z - 1) / 2,
            np.sqrt(3) * x * y,
            np.sqrt(3) * x * z,
            np.sqrt(3) * y * z,
        ]
    )
    assert np.max(abs(np.linalg.norm(q, axis=1) - 1)) < 1e-12
    return np.column_stack([u, q])


def instrument(info, tape):
    basis = detector(info["faces"])
    i, j = reader.layout(info).pair.T
    w = basis[i] - basis[j]
    cov = 3 * w.T @ w
    assert np.max(abs(cov[:3, 3:])) < 1e-10
    # No closing column. Row 0 is the opening following active close 1.
    y = (tape["lo"][1:] + tape["hi"][1:]) / 2
    return basis, cov, y @ w


def split(q, parent):
    count = np.abs(q).sum(1)
    assert np.all(count[-1:] == 0) and np.all(count[:-1] > 0)
    tail = np.flatnonzero(count == 2)
    assert len(tail) and np.array_equal(tail, np.arange(tail[0], len(q) - 1))
    for sign in (1, -1):
        homes = (q[tail] == sign).argmax(1)
        assert np.all(parent[tail[1:], homes[1:]] == homes[:-1])
    return np.arange(len(q) - 1), tail


def centered(x):
    return x - x.mean(0)


def contrast(x, y, cov, nuisance=None):
    x, y = centered(x), centered(y)
    if nuisance is not None:
        other = np.linalg.qr(centered(nuisance), mode="reduced")[0]
        x = x - other @ (other.T @ x)
        y = y - other @ (other.T @ y)
    n, d = x.shape
    if np.linalg.matrix_rank(x) < d:
        return dict(count=n, deficient=True)
    basis = np.linalg.qr(x, mode="reduced")[0]
    white = np.linalg.inv(np.linalg.cholesky(cov).T)
    M = basis.T @ y @ white
    F = basis.T @ x @ white
    sv = np.linalg.svd(M, compute_uv=False) ** 2
    power = float(np.sum((M - F) ** 2))
    scale = float(np.sum(F**2))
    gain = float(np.sum(M * F) / scale)
    se = scale**-0.5
    half = float(norm.isf(ALPHA / 2)) * se
    return dict(
        count=n,
        singular=sv.tolist(),
        power=power,
        gain=gain,
        se=se,
        interval=[gain - half, gain + half],
        rank_tail=float(chi2.sf(sv[-1], d)),
        residual_tail=min(
            1.0, 2 * min(float(chi2.cdf(power, d * d)), float(chi2.sf(power, d * d)))
        ),
    )


def scores(seed, basis, cov, measured):
    parent, q, trips = load(seed)
    assert len(measured) == len(q) - 1
    all_rows, tail = split(q, parent)
    out = dict(
        first_pair=int(tail[0] + 1),
        returns=sum(t["start"] > int(tail[0]) for t in trips),
    )
    for name, rows in (("all", all_rows), ("pair", tail)):
        for band, col in ((1, slice(3)), (2, slice(3, None))):
            out[name + str(band)] = contrast(
                q[rows] @ basis[:, col], measured[rows, col], cov[col, col]
            )
    for name, sign in (("plus", 1), ("minus", -1)):
        own = sign * basis[(q[tail] == sign).argmax(1), :3]
        other = basis[(q[tail] == -sign).argmax(1), :3]
        out[name] = contrast(own, measured[tail, :3], cov[:3, :3], other)
    return out


def digest(*arrays):
    h = sha256()
    for a in arrays:
        h.update(a.astype("<f8").tobytes())
    return h.hexdigest()


def raw(path, target, seed):
    info, tape, manifest = surveys.open_survey(path, 0)
    data = json.loads((HERE / "survey.json").read_bytes())["histories"][seed]
    assert manifest == data["manifest"]
    basis, cov, y = instrument(info, tape)
    np.savez_compressed(target / (seed + "-moments.npz"), basis=basis, cov=cov, y=y)
    return dict(
        manifest=manifest, digest=digest(basis, cov, y), **scores(seed, basis, cov, y)
    )


def archived(seed):
    with np.load(HERE / (seed + "-moments.npz"), allow_pickle=False) as data:
        result = tuple(data[k] for k in ("basis", "cov", "y"))
    report = json.loads((HERE / "moment.json").read_bytes())
    assert digest(*result) == report["histories"][seed]["digest"]
    return result


def run(target, roots):
    d = {}
    for key, path in zip(SEEDS, roots, strict=True):
        d[key] = raw(path, target, key)
        print(key, "moments read", file=sys.stderr, flush=True)
    return dict(
        plan=sha256((HERE / "MOMENT_PLAN.md").read_bytes()).hexdigest(),
        survey=sha256((HERE / "survey.json").read_bytes()).hexdigest(),
        alpha=ALPHA,
        histories=d,
    )


if __name__ == "__main__":
    print(
        json.dumps(
            run(Path(sys.argv[1]), map(Path, sys.argv[2:])), indent=1, allow_nan=False
        )
    )
