"""A single Arc settlement, excluding only fivefold-invariant angular readings."""

from collections import deque
import argparse
import json
from pathlib import Path

import numpy as np
from scipy.linalg import helmert

from .. import record_law
from . import bands, receive

OUTPUT = Path(__file__).with_suffix(".json")
DEGREES = np.repeat(np.arange(1, 5), 2 * np.arange(1, 5))


def rotation(faces, site):
    """Extend the next-neighbour rotation at the launch corner by oriented faces."""
    third = {}
    for i, j, k in faces:
        third[i, j], third[j, k], third[k, i] = k, i, j
    fan = [j for i, j in third if i == site]
    if len(fan) != 5 or len(third) != 3 * len(faces):
        raise ValueError("not a fivefold oriented chart")
    start = min(fan)
    perm = {site: site, start: third[site, start]}
    todo = deque([(site, start)])
    seen = set()
    while todo:
        i, j = todo.popleft()
        if (i, j) in seen:
            continue
        seen.add((i, j))
        k = third[i, j]
        image = third[perm[i], perm[j]]
        if perm.setdefault(k, image) != image:
            raise ValueError("incompatible rotation")
        todo.extend([(i, k), (k, j), (j, i)])
    order = np.arange(np.max(faces) + 1)
    p = np.array([perm[i] for i in order])
    if not np.array_equal(p[p[p[p[p]]]], order) or not all(
        third[p[i], p[j]] == p[k] for (i, j), k in third.items()
    ):
        raise ValueError("failed fivefold symmetry")
    return p


def complement(p):
    """Orthonormal columns summing to zero on each orbit. Omit fixed vertices."""
    orbits = [np.arange(len(p))]
    for _ in range(4):
        orbits.append(p[orbits[-1]])
    rings = np.stack(orbits, axis=1)
    rings = rings[(rings[:, 0] == rings.min(axis=1)) & (rings[:, 0] != rings[:, 1])]
    q = np.zeros((len(p), 4 * len(rings)))
    for j, ring in enumerate(rings):
        q[ring, 4 * j : 4 * j + 4] = helmert(5).T
    return q


def system(faces):
    surface = bands.chart(faces)
    site = faces[0][0]
    p = rotation(faces, site)
    fixed = np.flatnonzero(p == np.arange(len(p)))
    if set(fixed) != {site, surface.opposite[site]}:
        raise ValueError("wrong axis")
    q = complement(p)
    full, _, B = bands.modes(surface)
    K = B.T @ B
    commute = float(np.max(abs(K[p][:, p] - K)))
    sub = B @ q
    eig, basis = np.linalg.eigh(sub.T @ sub)
    k = eig[: len(DEGREES)]
    v = q @ basis[:, : len(k)]
    residual = float(np.max(abs(K @ v - v * k)))
    if commute > 1e-11 or residual > 1e-11 or np.any(v[fixed]):
        raise ValueError("launch leakage or broken symmetry")
    # Whole groups isolated by the gaps in the unprojected spectrum.
    for ell in range(1, 5):
        end = (ell + 1) ** 2
        if full[end] - full[end - 1] < 1e-6:
            raise ValueError("unclear shell boundary")
        if np.sum(eig < (full[end] + full[end - 1]) / 2) != ell * (ell + 1):
            raise ValueError("wrong retained dimension")
    checks = dict(
        fixed=fixed.tolist(),
        rings=q.shape[1] // 4,
        commutator=commute,
        residual=residual,
        retained=k.tolist(),
    )
    return surface, (k, v, B), checks


def scores(k, radius, y, p, z, drive):
    scale = bands.SPEED / radius
    comparisons = dict(
        cylinder=record_law.rotation(scale * (DEGREES + 0.5)),
        no_curvature=record_law.rotation(scale * np.sqrt(DEGREES * (DEGREES + 1))),
        frozen=(0 * k, 0 * k),
    )
    paths = {
        name: record_law.path(k, bands.S, y, p, z, drive, alt)
        for name, alt in comparisons.items()
    }
    rows = []
    for t in sorted({1, 8, 32, 64, len(y)}):
        if t > len(y):
            continue
        for degree in range(1, 5):
            count = degree * (degree + 1)
            row = dict(passes=t, degree=degree, modes=count, reports=3 * count * t)
            for name, curve in paths.items():
                kl, log, chi = curve[t - 1, :count].sum(axis=0)
                row[name] = dict(
                    kl=float(kl),
                    log_ratio=float(log),
                    tv_upper=min(1.0, float(np.sqrt(kl / 2))),
                )
                row["source_chi2"] = float(chi)
            rows.append(row)
    return rows


def assess(seed):
    log, tape, receipts = receive.both(seed)
    surface, modes, checks = system(log["faces"])
    k, y, p, z, drive, launch = bands.project(log, tape, surface, modes)
    if np.any(launch) or np.count_nonzero(tape["rate"][..., 3]) != 1:
        raise ValueError("expected one orthogonal launch")
    return dict(
        seed=seed,
        receipts=receipts,
        checks=checks,
        pulse_projection=float(abs(launch).max()),
        rows=scores(k, surface.radius, y, p, z, drive),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    data = [assess(seed) for seed in (1804, 2804, 3804)]
    text = json.dumps(data, indent=2, allow_nan=False) + "\n"
    if args.write:
        OUTPUT.write_text(text)
    else:
        print(text, end="")
