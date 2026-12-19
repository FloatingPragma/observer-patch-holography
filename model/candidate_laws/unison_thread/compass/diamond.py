"""Project actual opening meters onto the first three angular gradients."""

import json
from math import sqrt
import numpy as np
from scipy.optimize import brentq
from scipy.stats import ncx2

from ...chime import sphere
from ..radial import project
from . import archive

SIGMA = sqrt(3)
TAIL = 0.0005


def band(info, frame):
    v, lam, pairs, _, _, dims, nu, _ = frame
    if dims[0] != 3 or nu[0] != 1 or not nu[1] > 1:
        raise ValueError("no isolated dipole")
    v = v[:, :3] / np.sqrt(lam[:3])
    a, b = pairs.T
    gradients = v[a] - v[b]
    np.testing.assert_allclose(gradients.T @ gradients, np.eye(3), atol=1e-9, rtol=0)
    loads = sphere._codes(info)[:, 2::3].T.astype(int) // 3 % 3
    changes = loads[:-1] - info["initial_loads"]
    if changes.sum(1).any():
        raise ValueError("charge change")
    return changes @ v, gradients


def contrast(xt, yt):
    length = float(np.linalg.norm(xt))
    if not length > 0:
        raise ValueError("unresolved direction")
    reading = float(np.sum(xt * yt) / length)
    return dict(
        predicted=length,
        measured=reading,
        z=reading / SIGMA,
        lower=max(0.0, reading - 5 * SIGMA) ** 2 / 12,
    )


def centered(z):
    return z - z.mean(axis=0)


def isotropic(yt):
    v = float(np.sum(centered(yt) ** 2) / 3)
    df = 3 * (len(yt) - 1)
    n = 0.0
    if ncx2.sf(v, df, 0) < TAIL:
        n = brentq(lambda a: ncx2.sf(v, df, a) - TAIL, 0.0, v)
    return dict(squared=v, df=df, lower=n / 4)


def measure(xt, yt):
    single = int(np.argmax(np.sum(xt**2, axis=1)))
    norms = np.linalg.norm(xt[:, None, :] - xt[None, :, :], axis=2)
    i, j = np.unravel_index(norms.argmax(), norms.shape)
    return dict(
        close=single + 1,
        pair=[int(i) + 1, int(j) + 1],
        individual=contrast(xt[single], yt[single]),
        stacked=contrast(xt, yt),
        varying=contrast(centered(xt), centered(yt)),
        difference=contrast((xt[i] - xt[j]) / sqrt(2), (yt[i] - yt[j]) / sqrt(2)),
        isotropic=isotropic(yt),
    )


def report():
    results = {}
    last = None
    for key in archive.cases():
        info, tape = archive.inputs(key)
        mesh = info["faces"], info["neighbors"]
        if mesh != last:
            last = mesh
            frame = project.frame(info)
            check = project.frame(info, check=True)
        x, g = band(info, frame)
        y = (tape["lo"][1:] + tape["hi"][1:]) / 2
        z = y @ g
        m = measure(x, z)
        # Alternate angular frame, adjacency and projection through divergence.
        v, lam, pair = check[:3]
        np.testing.assert_array_equal(pair, frame[2])
        a, b = pair.T
        div = np.stack(
            [
                np.bincount(a, h, minlength=len(v))
                - np.bincount(b, h, minlength=len(v))
                for h in y
            ]
        )
        z2 = (div @ v[:, :3]) / np.sqrt(lam[:3])
        x2, g2 = band(info, check)
        change = g2.T @ g
        error = float(max(abs(z2 @ change - z).max(), abs(x2 @ change - x).max()))
        if error > 1e-8:
            raise ArithmeticError("changed dipole")
        results[key] = dict(**m, comparison_error=error, next_degree=float(frame[6][1]))
    return dict(
        plan=archive.digest(archive.HERE / "DIAMOND_PLAN.md"),
        records=archive.digest(archive.ROOT / "hashes.json"),
        starts=results,
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=1, allow_nan=False))
