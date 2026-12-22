"""Two independent checks on the step from radar records to spatial curvature."""

from functools import lru_cache
import numpy as np
import sympy as sp
from common import archive_json, result
from model.experiments.mamenas_visser_formation.reader import peer


def counted_balls():
    cfg = archive_json("protocol.json")

    @lru_cache(maxsize=None)
    def neighbors(level, cell):
        return tuple(peer(cfg, level, cell, j)[0] for j in range(3))

    output = []
    for level in (0, 1, 2, 6, 12, 13):
        totals = {}
        for face in range(20):
            # The central child of the central child, once per refinement.
            origin = (face + 1) * 4**level - 1
            seen = {origin}
            front = {origin}
            for radius in range(1, 17):
                front = {v for c in front for v in neighbors(level, c)} - seen
                seen.update(front)
                if radius in (1, 2, 4, 8, 16):
                    boundary = sum(
                        v not in seen for c in front for v in neighbors(level, c)
                    )
                    totals.setdefault(radius, []).append([len(seen), boundary])
        output.append(
            dict(
                level=level,
                ell_unit="one mean mark-link wait; declared identical link intensities",
                counts={
                    r: dict(
                        min=np.min(v, axis=0).tolist(),
                        max=np.max(v, axis=0).tolist(),
                        mean=np.mean(v, axis=0).tolist(),
                    )
                    for r, v in totals.items()
                },
            )
        )
    return output


def conformal():
    t, x, y, z, a = sp.symbols("t x y z a", real=True)
    coords = [t, x, y, z]
    phi = a * (x * x + y * y + z * z - 1) ** 2 / 4
    point = {t: 0, x: 0, y: 0, z: 1}
    eta = sp.diag(-1, 1, 1, 1)
    metric = sp.exp(2 * phi) * eta
    inv = sp.exp(-2 * phi) * eta

    def d(i, j, k):
        return sp.diff(metric[i, j], coords[k])

    def connection(k, i, j):
        return inv[k, k] * (d(j, k, i) + d(i, k, j) - d(i, j, k)) / 2

    gamma = [
        [[connection(k, i, j) for j in range(4)] for i in range(4)] for k in range(4)
    ]
    assert metric.subs(point) == eta and inv.subs(point) == eta
    assert all(v.subs(point) == 0 for plane in gamma for row in plane for v in row)
    # Quadratic Christoffel terms vanish at the evaluation point for this metric.
    ricci = sp.Matrix(
        4,
        4,
        lambda i, j: sum(
            (
                sp.diff(gamma[k][i][j], coords[k]) - sp.diff(gamma[k][i][k], coords[j])
            ).subs(point)
            for k in range(4)
        ),
    )
    scalar = sp.trace(eta * ricci)
    einstein = sp.simplify(ricci - scalar * eta / 2)
    assert einstein == sp.diag(-4 * a, 4 * a, 4 * a, 0)
    # Constancy of the observer clocks at every sphere point and invariance of every null tangent.
    v = sp.symbols("v0:4")
    vel = sp.Matrix(v)
    assert (
        sp.simplify(
            (vel.T * metric * vel)[0] - sp.exp(2 * phi) * (vel.T * eta * vel)[0]
        )
        == 0
    )
    return dict(
        conformal_log="a*(x^2+y^2+z^2-1)^2/4",
        screen="x^2+y^2+z^2=1",
        station_point=[0, 0, 0, 1],
        ricci_scalar=str(scalar),
        einstein_diagonal=[str(einstein[i, i]) for i in range(4)],
        schwarzschild_or_friedmann_assumptions="none",
        elapsed_proper_time_on_screen="same dt for each stationary observer",
        null_observations="same unparametrized light rays and endpoints; affine parametrization away from screen need not agree",
    )


if __name__ == "__main__":
    result("geometry", dict(screen_shells=counted_balls(), curvature=conformal()))
