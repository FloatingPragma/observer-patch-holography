"""A radar chart centred on a participant in one delivered L1 history."""

import json
from pathlib import Path
import numpy as np

from ....unison_reply import front, packet
from ..refinement import chart, read
from ..windows import schedule
from . import fresh, radial

OUT = Path(__file__).with_suffix(".json")
SEED = 202612928
HOME = 8
WITNESS = [61, 68, 63, 7, 5, 60]


def directions(info):
    edges, n = chart.bearings(info)
    return chart.unit(np.vstack((n[edges].sum(axis=1), n[info["faces"]].sum(axis=1))))


def radar(points, radii, observer):
    """Static optical H³ in normal coordinates at the observer. Outward axis last."""
    h = radial.patch(radial.BETA)["H"]
    axis = points[observer]
    u = np.arctanh(h * radii)
    orient = chart.unit(np.cross(axis, [0.0, 0.0, 1.0]))
    up = np.cross(axis, orient)
    longitudinal = points @ axis
    # In the unit optical hyperboloid, boost the observer to its origin.
    parallel = np.cosh(u[observer]) * np.sinh(u) * longitudinal - np.sinh(
        u[observer]
    ) * np.cosh(u)
    xy = np.sinh(u)[:, None] * (points @ np.column_stack([orient, up]))
    xyz = np.column_stack([xy, parallel])
    xyz[observer] = 0
    length = np.linalg.norm(xyz, axis=1)
    range_ = radial.BETA / h * np.arcsinh(length)
    return range_, xyz / np.where(length > 0, length, 1)[:, None]


def ancestors(visits, slot):
    """Strict transitive closure of the three local appointments at every home."""
    seen = np.zeros((120, 120), bool)
    last = [None] * len(visits)
    for a, b in front._contacts(visits):
        e = slot[a, b]
        for home in (a, b):
            prev = last[home]
            if prev is not None:
                seen[:, e] |= seen[:, prev]
                seen[prev, e] = True
            last[home] = e
    if np.any(np.diag(seen)):
        raise ValueError("cycle")
    return seen


def obstruction(q, slot, points):
    # The angle AC' and the angles on both sides of the chain must
    # form two spherical triangles. A positive Gram determinant suffices.
    trips = slot[np.arange(80)[:, None], q]
    a, b, c, d, e, f = WITNESS
    np.testing.assert_array_equal(trips[[11, 9]], [[a, b, c], [c, d, e]])
    assert a in trips[HOME]
    seen = ancestors(q, slot)
    assert all(seen[j, k] for j, k in zip(WITNESS[:4], WITNESS[1:5], strict=True))
    assert not any(seen[j, k] for j, k in [(a, f), (f, a), (e, f), (f, e)])

    def determinant(x, y, z):
        return 1 + 2 * x * y * z - x**2 - y**2 - z**2

    n = points
    left = [n[a] @ n[b], n[b] @ n[c], n[a] @ n[f]]
    right = [n[c] @ n[d], n[d] @ n[e], n[f] @ n[e]]
    masses = [float(determinant(*leg)) for leg in (left, right)]
    if min(masses) <= 0:
        raise ValueError("infeasible triangle")
    return dict(
        write=11,
        chain=WITNESS[:5],
        incomparable=f,
        cosines=[left, right],
        determinants=masses,
    )


def report():
    info, tape, _ = dict(fresh.load())[SEED, 0, -1, 0]
    slot, models = radial.frames(info)
    points = directions(info)
    n = 120 + HOME
    metric = models["patch"]
    light = metric["cost"]
    free = metric["free"]
    ground = points.copy()
    points = np.vstack([points, points[120:]])
    low = radial.patch(radial.BETA)["low_radius"]
    radii = np.r_[np.full(200, radial.R), np.full(80, low)]
    r, b = radar(points, radii, n)
    np.testing.assert_allclose(r[:200], light[n], atol=2e-14, rtol=0)
    mesh = schedule.reader.layout(info)
    transfers = front._gains(mesh, read.words(info), tape["lab"])
    frames = []
    for j, q in enumerate(tape["lab"]):
        # Write w closes at t=w−1 on the previous loop-time convention.
        # The clock flight for the first active write starts at t=−1.
        result = schedule.solve(light, slot, q)
        epoch = j - 1 + free + result["earliest"]
        seen = ancestors(q, slot)
        # Events are distinct even where two times are equal.
        causal = epoch[None, :] - epoch[:, None] >= light[:120, :120] - 1e-12
        np.fill_diagonal(causal, False)
        if np.any(seen & ~causal):
            raise ValueError("missed precedence")
        frames.append(
            dict(
                write=j + 1,
                clock_turn=j - 1 + free / 2,
                ordered=int(seen.sum()),
                extra=int((causal & ~seen).sum()),
                contact_times=epoch.tolist(),
                gains=transfers[j].tolist(),
            )
        )
    return dict(
        seed=SEED,
        home=HOME,
        receipt=packet.digest(fresh.paths("fresh")[0]),
        pairs=mesh.pair.tolist(),
        range=r.tolist(),
        bearing=b.tolist(),
        frames=frames,
        witness=obstruction(tape["lab"][10], slot, ground),
    )


if __name__ == "__main__":
    data = report()
    print(
        data["witness"],
        sum(r["ordered"] for r in data["frames"]),
        sum(r["extra"] for r in data["frames"]),
    )
    print(
        data["range"][61], data["range"][208], data["frames"][10]["contact_times"][61]
    )
    OUT.write_text(
        json.dumps(data, separators=(",", ":"), allow_nan=False).replace(
            '},{"write":', '},\n{"write":'
        )
        + "\n"
    )
