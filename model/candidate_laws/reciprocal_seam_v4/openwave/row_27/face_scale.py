"""H's two electric seams and the shared-score test on stopped transfers."""

import json
from math import log
from pathlib import Path

import numpy as np
import sympy as sp

from ..row_26 import two_units
from . import aperture_delay as ad
from . import fork_light as fork

OUT = Path(__file__).with_suffix(".json")
STEP = sp.Rational(1, 3)
doors = two_units.doors
rc = doors.rc


def faces():
    """Columns C,U,F. Find every registered face touching the two regions."""
    _, read = ad.field()
    names = json.loads(rc.matched.n.OUT.read_bytes())["holders"] | {"V": ad.V}
    patches = [fork.cells(read, (ad.H, k)) for k in (0, 8, 2)]
    rank = {edge: i for i, face in enumerate(patches) for edge in face}
    assert len(rank) == sum(map(len, patches))
    assert all(
        set(rank[names[ch], p] for ch in label for p in read(names[ch])) == expect
        for label, expect in [("GHI", {0, 1, 2}), ("BFA", {2})]
    )

    def col(edge):
        a, b = map(names.get, edge)
        (p,) = (port for port, entry in read(a).items() if entry == (b, True))
        ans = sp.eye(3)
        return ans[:, rank[a, p]] - ans[:, rank[b, fork.OTHER[p]]]

    assert read(ad.H)[0] == (ad.G, True) and read(ad.H)[8] == (ad.V, True)
    inputs = sp.Matrix.hstack(*map(col, ("IG", "GH", "HV")))
    outputs = sp.Matrix.hstack(*map(col, ("HG", "HV")))
    assert col("AB").is_zero_matrix and col("BF").is_zero_matrix
    return inputs, outputs, [sp.Rational(len(c), 6) for c in patches]


def traces(areas, step=STEP):
    """Columns vacancy at I,G,H,V. H0 then H8, before and after one field write."""
    feed, taps, _ = faces()
    electric = sp.Matrix(3, 4, lambda i, j: -1 if j <= i else 0)
    start = sp.Matrix.vstack(-electric[1, :], electric[2, :])
    coefficients = step**2 * sp.diag(*areas).inv()
    end = start - taps.T * coefficients * feed * electric
    # Independently launch unit face flux through H0, H8 with all matter fixed.
    pilot = taps.T * coefficients * taps / step
    return start, end, pilot


def decode(start, end):
    """Allow different offsets at each cut, one positive gain per port."""

    def subtract(z):
        return z - z[:, 3] * sp.ones(1, 4)

    a, b = map(subtract, (start, end))
    inc = sp.diag(a[0, 1], -a[1, 2]).inv() * (b - a)
    c = -inc[0, 2]
    u = inc[1, 2] - c
    f = -inc[0, 1] - 2 * c
    return (c, u, f), inc


def scales(rates, pilot):
    """One calibrated off-diagonal magnetic tap fixes the remaining common factor."""
    step = -rates[0] / pilot[0, 1]
    return step, [step**2 / r for r in rates]


def channel():
    """Unmonitored material transfers. Rows I,G,H,V against the three sectors."""
    paths = np.linalg.matrix_power(rc.ordered_gate(), 3)[:, 18:].reshape(4, 6, 6)
    effects = paths.conj().transpose(0, 2, 1) @ paths
    return np.einsum("vij,sji->vs", effects, doors.sectors()).real


def minimum(p):
    """Costs of matching the two conditional differences, independent of offsets."""
    blank = p @ doors.BLANK
    d = (p[2:, :2] - p[2:, 2, None]).T
    target = np.array([log(2) + 0.3 * log(3), log(2) / 2 + 0.375 * log(3)])
    weights = np.linalg.solve(d, target)
    return (
        weights,
        blank[2:] @ abs(weights),
        blank[2:] @ np.sum(abs(np.linalg.inv(d)), axis=1),
    )


def report():
    data = json.loads(two_units.OUT.read_bytes())
    assert data["manifest_sha256"] == fork.MANIFEST
    areas = faces()[2]
    initial, later, pilot = traces(areas)
    rates, inc = decode(initial, later)
    h, inferred = scales(rates, pilot)
    assert (h, inferred) == (STEP, areas)
    table = channel()
    weights, cost, error = minimum(table)

    # Uniformly permute the input slots on separate copies for the frequency test.
    def change(name):
        return np.array(
            [
                float(sp.Rational(x))
                for x in data["GHI_through_I_and_V"][name]["sector_change"]
            ]
        )

    return dict(
        release=data["release"],
        manifest_sha256=fork.MANIFEST,
        transferred=dict(zip("IGHV", rc.registration()[0], strict=True)),
        scope="Stopped charge at nine visits and one held field write. No physical length unit.",
        face_order="CUF",
        incident_areas=list(map(int, areas)),
        port_order=["H0", "H8"],
        vacancy_order="IGHV",
        electric_before=initial.tolist(),
        increment=inc.tolist(),
        magnetic_pilot=pilot.tolist(),
        dimensionless_rates=rates,
        inferred_step=h,
        by_sector=table.round(12).tolist(),
        blank=(table @ doors.BLANK).round(12).tolist(),
        frequency_slopes={
            key: (table @ change(key)).round(12).tolist()
            for key in ("binary", "ternary")
        },
        score_H_V_relative_G=weights.round(8).tolist(),
        minimum_mean_disagreement=round(float(cost), 8),
        conditional_error_cost=round(float(error), 8),
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=2, default=str))
