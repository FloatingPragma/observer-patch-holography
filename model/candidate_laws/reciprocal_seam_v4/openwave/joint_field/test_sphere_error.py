"""Verify the Level 3 truncation bound in sphere_error.md."""

from fractions import Fraction as Q
from math import factorial

import numpy as np

from . import sphere_field as sf


def energy_bound(r, cap):
    # Rational upper bounds on sqrt(3/4) and exp(2r²), with a geometric tail.
    linear = Q(867, 1000)
    assert linear**2 > Q(3, 4)
    x = 2 * r**2
    assert x < 2
    ex = sum(x**j / factorial(j) for j in range(16))
    ex += x**16 / factorial(16) / (1 - x / 17)
    return (
        2
        * ex
        * r ** (2 * cap + 1)
        / factorial(cap)
        * ((3 * r + linear) * (cap + 1) + 2 * r * (3 * r**2 + 2 * linear * r + Q(1, 4)))
    )


def test_geometry_and_energy_error():
    chart, link, _ = sf.sphere_input.prepare()
    seam = chart.index[link]
    assert (sf.STEPS, sf.CAP, sf.J, sf.KAPPA, sf.H, sf.CHI) == (
        4,
        12,
        3,
        18,
        1 / 3,
        1 / 108,
    )
    # Exact curl norm estimate. A loop bordering the same face twice cancels.
    rows = [[] for _ in chart.seams]
    for i, face in enumerate(chart.curl):
        for edge, sign in face.items():
            rows[edge].append((i, sign))
    assert all(not row or sorted(s for _, s in row) == [-1, 1] for row in rows)
    assert max(len(f) / Q(a) for f, a in zip(chart.curl, chart.areas, strict=True)) == 6
    assert sum(1 / Q(chart.areas[i]) for i, _ in rows[seam]) == 2
    r = Q(878, 1000)
    assert r**4 > Q(4, 18) ** 4 * 9**2 * 3
    assert energy_bound(r, sf.CAP) < Q(4, 10**8)

    # Separate, numerical calibration of the sharper r. The energy of the
    # isolated unit write tests both its magnetic shear and the energy units.
    out, wave = sf.coordinates(chart, seam)
    r_num = Q(622, 1000)
    assert np.linalg.norm(wave, axis=1).sum() / 18 < float(r_num)
    assert energy_bound(r_num, sf.CAP) < Q(245, 10**14)
    size = out["transform"].shape[-1]
    out["mean"] = np.zeros((sf.STEPS + 1, 1, size))
    out["mean"][..., -1] = 1
    out["cov_change"] = np.zeros((sf.STEPS + 1, 1, size, size))
    price = sf.field_energy(out).sum(axis=2)
    write = (out["active_sample"] ** 2 / out["eigenvalues"]).sum() / 4
    assert 0.0804 < write < 0.0805
    np.testing.assert_allclose(price, write, rtol=0, atol=1e-13)
