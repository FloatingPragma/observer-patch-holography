"""A four-visit test of interaction energies on all incident faces and their links."""

from math import isqrt

import sympy as sp

from ...research.free_records.box import cli
from ...source import check_chart
from .patch import PATCH
from .reach import matrices


def system(c):
    C = sp.zeros(len(c.seams), c.faces)
    for j, face in enumerate(c.curl):
        for i, x in face.items():
            C[i, j] = x
    assert C * sp.ones(c.faces, 1) == sp.zeros(len(c.seams), 1)
    h = sp.Rational(1, 3)
    a = sp.diag(*[1 / x for x in c.areas])
    axes = [c.index[p] for p in PATCH]
    faces = [f for f in range(c.faces) if any(C[axes, f])]
    links = [i for i in range(C.rows) if any(C[i, faces])]
    assert (len(links), len(faces)) == (23, 3)
    basis = sp.diag(C[:, :-1], sp.eye(c.faces)[:, :-1])
    basis[-1, -26:] = -sp.ones(1, 26)
    price = sp.diag(sp.eye(C.rows), a)
    price[: C.rows, C.rows :] = -h * C * a / 2
    price[C.rows :, : C.rows] = -h * a * C.T / 2
    p, flux = basis[: C.rows, :], basis[C.rows :, :]
    panels = []
    drives = []
    for n in range(6):
        panels.append((p, flux))
        drives.append(p[axes, :])
        flux = flux - h * C.T * p
        p = p + h * C * a * flux
    return C, a, axes, faces, links, basis.T * price * basis, panels, drives


def solve(c, wide):
    C, a, axes, faces, links, price, panels, drives = system(c)
    boundary = links if wide else axes
    target = 1 if wide else 0
    t0 = 2 if wide else 1
    rows = []
    for t in (0, 4):
        p, f = panels[t]
        rows.extend([p[boundary, :], f[faces, :]])
    m = sp.Matrix.vstack(*rows, *drives[1:4])
    rhs = sp.zeros(m.rows, 1)
    rhs[-6 + 2 * (t0 - 1) + target] = 1
    active = list(m.T.rref()[1])
    block = m[active, :]
    # Minimize the incoming positive field price at fixed comparisons.
    dual = price.inv(method="DM") * block.T
    coord = dual * (block * dual).inv(method="DM") * rhs[active, :]
    assert m * coord == rhs
    unit = (coord.T * price * coord)[0]
    assert unit > 0
    # Power of two with the quadratic cost no more than one before chi.
    denom = 1
    while denom**2 < unit:
        denom *= 2
    assert (denom // 2) ** 2 < unit
    return coord / denom, dict(
        endpoint_links=[list(c.seams[i]) for i in boundary],
        endpoint_faces=faces,
        adjusted_stop=t0,
        adjusted_link=list(c.seams[axes[target]]),
        rank=len(active),
        unit_cost=str(unit),
        denominator=denom,
        scaled_price=float(unit / denom**2 / 108),
        next_control=list(map(float, drives[5] * coord / denom)),
        gain_floor=str(sp.Rational(2 * 3 * 89, 108 * denom * 1000)),
    )


def lower_bounds(k, axes, base, first, second):
    # Input at the first of the three visits is sharp on tip 'second'.
    # The middle visit 'second' can move it back to 10.
    i, j = axes[first], axes[second]
    v = sp.Rational(22, 7) ** 2 / 16
    m1 = base - k * base - 3 * k[:, j]
    m2 = 2 * m1 - k * m1 - base
    shift1 = m1[j] + sp.Rational(3, 2)
    shift2 = m2[i] + sp.Rational(3, 2)
    p = sp.Rational(1, 2) - v * (13 + shift1**2) / (3 * 36**2)
    # Round the triangle bound on ||(y_2+3/2) psi|| up to .001.
    var = 13 + shift2**2
    rounded = sp.Rational(1 + isqrt(int(10**6 * var)), 1000)
    assert rounded**2 > var
    bound = rounded + 3 * abs(k[i, j])
    exposure = (sp.Rational(1, 2) - sp.Rational(100000, 314159)) * p - v * bound**2 / (
        15 * 36**2
    )
    assert exposure > sp.Rational(89, 1000)
    return dict(
        mean_one=str(m1[j]),
        mean_two=str(m2[i]),
        probability_floor=float(p),
        norm_upper=str(bound),
        exposure_floor=float(exposure),
    )


def read(mounted=False):
    info = check_chart(mounted)
    c, _, k, _ = matrices()
    axes = [c.index[p] for p in PATCH]
    base = sp.zeros(k.rows, 1)
    for edge, value in (((10, 36), -3), ((36, 39), -1), ((36, 74), -1)):
        base[c.index[edge]] = value
    out = {}
    for wide in (False, True):
        _, data = solve(c, wide)
        data.update(lower_bounds(k, axes, base, int(wide), 1 - int(wide)))
        out["incident" if wide else "contacts"] = data
    return dict(manifest=info["manifest_sha256"], archive=info["archive_sha256"], **out)


if __name__ == "__main__":
    cli(read, __file__)
