"""Measured charge multipoles and a conditional optical inequality."""

import json
from math import pi, sqrt

import numpy as np

from . import sky

C = np.array([sqrt(3 / (8 * pi))] * 3 + [sqrt(5 / (24 * pi))] * 5)


def centered(a):
    return a - a.mean(axis=0)


def residual(target, nuisance):
    x = centered(nuisance)
    u, s, _ = np.linalg.svd(x, full_matrices=False)
    if s[-1] < 1e-8:
        raise ValueError("unresolved contaminant subspace")
    d = centered(target)
    return d - u @ (u.T @ d)


def contrast(weight, obs, cov):
    norm = float(np.sum(weight * weight))
    val = float(np.sum(weight * obs))
    var = float(np.sum((weight @ cov) * weight))
    if norm < 1e-10 or var <= 0 or np.max(abs(weight.sum(axis=0))) > 1e-8:
        raise ValueError("unusable weights")
    low = max(0.0, abs(val) - 5 * sqrt(var))
    return dict(
        value=val,
        error=sqrt(var),
        lower=low,
        norm2=norm,
        gain=val / norm,
        se=sqrt(var) / norm,
        static_excluded=low > 0,
        unit_inside=abs(val - norm) <= 5 * sqrt(var),
        power_floor=low**2 / norm,
    )


def score(info, obs, path):
    keep, q, _ = sky.source(info)
    if obs.shape != (len(q), 8):
        raise ValueError("mismatched detections")
    z = sky.directions(info)
    a, b = sky.layout(info).pair.T
    edge = z[a] - z[b]
    cov = 3 * edge.T @ edge
    single = -(q < 0).astype(float) @ z
    positive = (q > 0).astype(float) @ z
    out = dict(
        first=int(keep[0] + 1),
        last=int(keep[-1] + 1),
        cuts=len(q),
        doubles=int((q[0] > 0).sum()),
        contacts=len(path),
        moves=int((path[:, -1] == 12).sum()),
        visited=int(len(np.unique(q.argmin(axis=1)))),
        writes_with_moves=len(np.unique(path[path[:, -1] == 12, 0])),
    )
    for name, index in [("dipole", slice(3)), ("quadrupole", slice(3, 8))]:
        y = obs[:, index]
        v = cov[index, index]
        each = {}
        for key, target, other in [
            ("vacancy", single, positive),
            ("positive", positive, single),
        ]:
            r = residual(target[:, index], other[:, index])
            each[key] = contrast(r, y, v)
            if key == "vacancy" and name == "dipole":
                u, s, _ = np.linalg.svd(r, full_matrices=False)
                if s[-1] < 1e-8:
                    raise ValueError("rank-deficient path")
                white = np.linalg.solve(np.linalg.cholesky(v), y.T).T
                singular = np.linalg.svd(u.T @ white, compute_uv=False)
                each["plane"] = dict(
                    design=s.tolist(),
                    observed=singular.tolist(),
                    excludes=bool(singular[-1] > 5),
                )
        out[name] = each
    # Subtracting the opening charge is an offset and vanishes under centring.
    weighted = centered((single + positive) * C)
    optical = contrast(weighted, obs * C, C[:, None] * cov * C)
    out["optical"] = dict(
        **optical, sky_average_floor=optical["power_floor"] / (4 * pi * len(q))
    )
    return out


def report():
    return {key: score(*sky.read(key)) for key in sky.KEYS}


if __name__ == "__main__":
    print(json.dumps(report(), indent=1, allow_nan=False))
