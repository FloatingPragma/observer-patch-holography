"""Compare a true-bridge clock and field propagation on the same source trials."""

from hashlib import sha256
import json
from math import acos, hypot, sin, sqrt
from pathlib import Path

import numpy as np
import sympy as sp

from ...dynamics import Sector
from ...research.free_records.box import cli
from ...source import check_chart
from ..joint_field import vacuum
from ..joint_field.area import reconstruct

AREA = Path(vacuum.__file__).with_name("area.json")
KAPPA = 18


def clock(chart):
    # Both arms are gradients. In the second arm 12 carries the lower.
    for holder, potential in [(16, -4), (12, -7)]:
        e = chart.gradient({0: -1, 16: -4, 12: potential})
        assert {i: v for i, v in chart.divergence(e).items() if v} == {
            0: 1,
            3: 1,
            4: 1,
            holder: -3,
        }
        assert not any(sum(e[i] * s for i, s in col.items()) for col in chart.curl)
        assert not any(e[chart.index[a]] for a in vacuum.LINKS[:2])
    assert chart.bridge(chart.index[12, 16])
    sector = Sector(((16, 12),), {16: 5, 12: 0}, (0,))
    assert sector.fluxes == ((0,), (3,))
    return [float(sector.distribution(n)[5, 0]) for n in (1, 2, 3)]


def infer_clock(first, second):
    w = acos(sqrt(second / (4 * first)))
    g = sqrt(first) * w / sin(w)
    chi = 2 * sqrt(w**2 - g**2) / 9
    return g, chi, (g * sin(3 * w) / w) ** 2


def infer_lines(s):
    """Four consecutive diagonal second moments per known axis, no frequencies."""
    a, b, c = np.diff(s, axis=0)
    if np.any(abs(b) < 1e-12):
        raise ValueError("Unresolved central difference")
    rho = (a + c) / b
    return 2 - np.sqrt(2 + rho), s[3] + rho * c - b


def moments(record):
    values = np.array(record["electric_lower_triangles"])
    m = np.zeros((len(values), 26, 26))
    i, j = np.tril_indices(26)
    m[:, i, j] = m[:, j, i] = values
    return m


def read(mounted=False):
    info = check_chart(mounted)
    archive = AREA.read_bytes()
    data = json.loads(archive)
    assert data["manifest"] == info["manifest_sha256"] and data["count"] == 4
    chart, sites, c, areas, k, v, *_ = vacuum.modes()
    assert chart.sides[sites[0]] == ((0, 1), (7, -1))
    counts = clock(chart)
    g, chi, third = infer_clock(*counts[:2])
    assert abs(third - counts[2]) < 1e-13
    h = 2 * KAPPA * chi
    # Use the calibrated AXES of the earlier instrument. The spectral gains
    # and area scale are inferred below. Signs agree with the deposited rows.
    axes = (c / np.sqrt(areas)) @ v / np.sqrt(k)
    signs = np.sign(axes[np.argmax(abs(axes), axis=0), np.arange(len(k))])
    axes *= signs
    gram = (c.T @ c) ** 2
    determinant = int(sp.Matrix(gram.astype(int)).det())
    assert determinant > 0
    trials = {}
    pressures = {}
    for name, record in data["readings"].items():
        m = moments(record)
        diag = m.diagonal(axis1=1, axis2=2)
        lam, held = infer_lines(diag[:4])
        np.testing.assert_allclose(held, diag[4], atol=1e-10, rtol=0)
        kernel = (axes * lam) @ axes.T
        weights = np.linalg.solve(gram, np.diag(c.T @ kernel @ c))
        np.testing.assert_allclose((c * weights) @ c.T, kernel, atol=1e-10, rtol=0)
        area = h**2 / weights
        np.testing.assert_allclose(area, areas, atol=1e-9, rtol=0)
        a, _, b = sites
        assert abs(3 * kernel[b, a] - 2 / 29) < 1e-11
        assert abs(3 * kernel[a, b] - 2 / 29) < 1e-11
        z, prediction = reconstruct(lam, m[:4])
        np.testing.assert_allclose(prediction, m[4], atol=1e-9, rtol=0)
        phi = h * (c.T @ axes) / np.sqrt(lam)
        pressure = chi * np.diag(phi @ z @ phi.T)
        np.testing.assert_allclose(pressure, record["derivative"], atol=1e-9, rtol=0)
        pressures[name] = pressure
        trials[name] = dict(
            smallest_middle_difference=float(min(abs(diag[2] - diag[1]))),
            lambda_from_records=lam.tolist(),
            held_diagonal=held.tolist(),
            inferred_areas=area.tolist(),
            area_sum=float(sum(area)),
            signed_transfer_to_home=float(-3 * kernel[b, a]),
            signed_reverse=float(-3 * kernel[a, b]),
            uniform=float(sum(pressure / area)),
            source_faces_0_7=pressure[[0, 7]].tolist(),
        )
    # Fixed sum of areas. Move one unit of area infinitesimally from 0 to 7.
    contrast = pressures["strict"] - pressures["parked"]
    tangent = contrast[7] / areas[7] ** 2 - contrast[0] / areas[0] ** 2
    allowance = 2 * 0.000026 * (areas[7] ** -2 + areas[0] ** -2)
    assert tangent - allowance > 0.012
    # Changed law: same K and kappa, different phase per comparison.
    scale = 33 / 32
    shadow = hypot(g, scale * chi * 9 / 2)
    rival = (g * sin(2 * shadow) / shadow) ** 2
    assert abs(counts[1] - rival) > 0.00017
    return dict(
        level1=info,
        electric_source_sha256=sha256(archive).hexdigest(),
        bridge=dict(
            edge=[16, 12],
            lower_at_12=counts,
            g=g,
            chi=chi,
            third_prediction=third,
            assumed_kappa=KAPPA,
            h=h,
        ),
        gram_determinant=str(determinant),
        trials=trials,
        fixed_sum=dict(
            faces=[0, 7],
            action_difference=float(tangent),
            truncation_allowance=float(allowance),
        ),
        scale_control=dict(
            h_ratio=scale,
            area_ratio=scale**2,
            second_at_12=rival,
            gap=counts[1] - rival,
        ),
    )


if __name__ == "__main__":
    cli(read, __file__)
