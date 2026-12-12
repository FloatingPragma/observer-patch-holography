"""Two simultaneous releases and an annulus stress budget on the OW-26 preparations."""

import json
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path

import numpy as np

from model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.retarded.cold.region.disk.causal.shell.stress import (
    rim,
)


HERE = Path(__file__).resolve().parent


def trace(q, inner, outer):
    """q = (b/a)^3. Both accelerations are fractional, positive outward."""
    if q <= 1:
        raise ValueError("Need distinct ordered radii.")
    return 3 * (q * outer - inner) / (q - 1)


def budget(n, a, b):
    # Torus representatives in axial coordinates. A full two-step stencil
    # beyond the last cut fits strictly in the displayed coordinate box.
    if not (9 <= a < b and 16 * (b + 3) ** 2 < 3 * n**2):
        raise ValueError("Insufficient room for a protected two-rim survey.")
    i, j = rim.bound(a), rim.bound(b)
    e = F(i["exterior_work"]) + F(i["traction"]) + F(j["traction"])
    scaled = 3 * e * a**3 / (b**3 - a**3)
    return dict(
        period=n,
        cuts=[a, b],
        radius_cube_ratio=str(F(b**3, a**3)),
        limits=[i, j],
        annulus_and_both_rims_over_work=str(e),
        error_in_units_GW_over_inner_radius_cubed=str(scaled),
    )


def large_cut():
    # Same asymmetric launch as rim.run(), on the second registered period.
    n, a, b = 384, 120, 128
    r, lam, gain = rim.chart(n)
    q = np.zeros_like(r, dtype=float)
    u = q.copy()
    q[4, 0], q[1, -2] = 1, -2
    u[4, 0], u[-2, 4] = 2, 1
    v = rim.lap(u)
    z = q + v / 6
    work = rim.cost(z, v, lam, gain)
    for _ in range(2):
        z, v = rim.step(z, v)
    w, _, _, _, T = rim.split(z, v, gain, 0)
    np.testing.assert_allclose(w.sum(), work, rtol=1e-13)
    assert not np.any(w[r > a**2])
    cuts = [rim.cuts(i, r <= i**2, T) for i in (a, b)]
    assert all(x["bound_read"] == 0 for x in cuts)
    # Positive detector control, outside the launch class. Integrated flux
    # remains zero, with one mark on the outer rim and its opposite at home.
    v.fill(0)
    z.fill(0)
    v[b, 0], v[0, 0] = 1, -1
    w, _, _, _, T = rim.split(z, v, gain, 0)
    outer = rim.cuts(b, r <= b**2, T)
    assert outer["signed"] > 1 and w[b, 0] > 0
    out = budget(n, a, b)
    assert F(out["error_in_units_GW_over_inner_radius_cubed"]) < F(346, 10**135)
    out.update(
        age=2,
        split=0,
        crossing_counts=[x["edges"] for x in cuts],
        outside_absolute_work=0,
        both_traction_moments=[0, 0],
        edge_control_outer_moment=f"{outer['signed']:.8f}",
    )
    return out


def record():
    data = (rim.HERE / "readings.json").read_bytes()
    src = json.loads(data)
    rim.verify(src, rim.run())
    earlier = budget(192, 12, 16)
    for row in src["age_tests"]:
        i, j = row["12"], row["16"]
        if row["alpha"] == 0:
            assert i["outside"] == i["bound_read"] == j["bound_read"] == 0
        bound = i["outside"] + i["bound_read"] + j["bound_read"]
        assert bound < float(F(earlier["annulus_and_both_rims_over_work"]))
    assert F(earlier["error_in_units_GW_over_inner_radius_cubed"]) < F(1472, 10**6)
    # A massive source, in length units, m/a^3 = 2, Lambda = 3/16.
    q = F(27, 8)
    inner, outer = F(1, 16) - 2, F(1, 16) - 2 / q
    assert inner < outer < 0 and trace(q, inner, outer) == F(3, 16)
    assert trace(q, inner - F(1, 16), outer - F(1, 16)) == 0
    return dict(
        source_sha256=sha256(data).hexdigest(),
        analyses=[earlier, large_cut()],
        spherical_control=dict(
            ratio_cubed=str(q),
            fractional_accelerations=[str(inner), str(outer)],
            inferred_lambda=str(trace(q, inner, outer)),
            blank_subtracted=0,
        ),
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions.")
    print(json.dumps(record(), indent=2))
