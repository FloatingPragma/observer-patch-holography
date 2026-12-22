"""Reconstruct the two candidate screens from one measured edge vector."""

from itertools import combinations
import math

import numpy as np
from scipy.optimize import least_squares
from scipy.spatial import ConvexHull

from native import EDGES, FACES, law

ED = np.array(EDGES)
VERT = law.port_vectors()[0]
REGION = {0, 5, 7}
ORIGIN = np.zeros(3)


def rigidity(p):
    rows = np.zeros((30, 12, 3))
    dif = p[ED[:, 0]] - p[ED[:, 1]]
    unit = dif / np.linalg.norm(dif, axis=1)[:, None]
    rows[np.arange(30), ED[:, 0]] = unit
    rows[np.arange(30), ED[:, 1]] = -unit
    return rows.reshape(30, 36)


def gauges():
    translations = np.tile(np.eye(3), (1, 12))
    rotations = np.array([np.cross(unit, VERT).ravel() for unit in np.eye(3)])
    return np.vstack([translations, rotations])


def lengths(p):
    return np.linalg.norm(p[ED[:, 0]] - p[ED[:, 1]], axis=1)


def embedded(target):
    gauge = gauges()

    def residual(flat):
        p = flat.reshape(12, 3)
        return np.r_[lengths(p) - target, gauge @ (p - VERT).ravel()]

    def jac(flat):
        return np.vstack([rigidity(flat.reshape(12, 3)), gauge])

    fit = least_squares(
        residual, VERT.ravel(), jac=jac, gtol=1e-14, xtol=1e-14, ftol=1e-14
    )
    assert max(abs(residual(fit.x))) < 2e-12
    p = fit.x.reshape(12, 3)
    assert {tuple(sorted(f)) for f in ConvexHull(p).simplices} == set(FACES)
    return p


def area(a, b, c):
    return np.linalg.norm(np.cross(b - a, c - a)) / 2


def regional(p, delta=None, region=REGION):
    methods = []
    for tri in FACES:
        a, b, c = p[list(tri)]
        count = len(region.intersection(tri))
        v = np.linalg.det(np.stack([a, b, c])) / 6
        face_area = area(a, b, c) * count / 3
        volume = abs(v) * count / 3
        surface = face_area
        center = (a + b + c) / 3
        for u, w in combinations(tri, 2):
            if (u in region) != (w in region):
                surface += area(ORIGIN, (p[u] + p[w]) / 2, center)
        methods.append([volume, surface])
    return np.array(methods).sum(axis=0)


def derivative(dist):
    # The anchored length map is smooth. Differentiate its unique local branch.
    matrix = np.vstack([rigidity(VERT), gauges()])
    velocity = np.linalg.solve(matrix, np.r_[dist, np.zeros(6)]).reshape(12, 3)

    # Richardson extrapolation on the explicit volume/area formulas.
    def central(region, h):
        return (
            regional(VERT + h * velocity, region=region)
            - regional(VERT - h * velocity, region=region)
        ) / (2 * h)

    result = []
    for region in (REGION, set(range(12))):
        volume, surface = regional(VERT, region=region)
        dv, da = (4 * central(region, 0.0001) - central(region, 0.0002)) / 3
        result.append(
            dict(
                volume=volume,
                area=surface,
                volume_slope=dv,
                area_slope=da,
                fixed_volume_area_slope=da - 2 * surface * dv / (3 * volume),
            )
        )
    return result


def face_consistency(ratios, sector):
    p = law.port_vectors()[sector]
    edge_sum = {e: ratios[k] * (p[e[0]] + p[e[1]]) for k, e in enumerate(EDGES)}

    def leg(u, v, w):
        return np.linalg.norm(
            edge_sum[tuple(sorted((u, w)))] - edge_sum[tuple(sorted((v, w)))]
        )

    lens = {
        f: {
            (u, v): leg(u, v, next(k for k in f if k not in (u, v)))
            for u, v in combinations(f, 2)
        }
        for f in FACES
    }
    residuals = []
    for e in EDGES:
        f, g = [f for f in FACES if set(e) <= set(f)]
        residuals.append(lens[g][e] - lens[f][e])
    loops = []
    for v in range(12):
        faces = [f for f in FACES if v in f]
        route = [faces[0]]
        for _ in range(4):
            route.append(
                next(
                    f
                    for f in faces
                    if f not in route and len(set(f) & set(route[-1])) == 2
                )
            )
        change = 0.0
        for f, g in zip(route, route[1:] + route[:1]):
            edge = tuple(sorted(set(f) & set(g)))
            change += math.log(lens[f][edge] / lens[g][edge])
        loops.append(change)
    return dict(edge_difference=residuals, dual_log_scale=loops)
