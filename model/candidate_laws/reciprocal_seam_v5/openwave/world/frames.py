"""Reconstruct comparison events from each receiver's own version and three coordinates."""

import json
from fractions import Fraction
from functools import cache

import numpy as np

from .records import HERE, glue, stream, tables


def coordinates(relative, axis):
    return relative[:, 1:] - relative[:, 0, None] * [1, axis, 1]


def recover(triples, counts, near, axis):
    if axis == 1:
        return glue.invert(triples.T, counts, near).T
    # Collider world mode, changed quotient. Retain twice the base for exact division.
    a = np.array([1, axis, 1])
    limit = counts if near else -counts
    candidates = np.column_stack((2 * limit, (limit[:, None] - triples) * (2 // a)))
    twice = (np.min if near else np.max)(candidates, axis=1)
    assert np.all(twice % 2 == 0)
    base = twice // 2
    return np.column_stack((base, triples + base[:, None] * a))


@cache
def frames():
    homes, charts = tables()
    observed = np.array([item["versions"] for item in homes.values()])
    views = []
    for chart in range(4):
        points, anchors = charts[chart // 2]
        axis = 1 + chart % 2
        for j, anchor in enumerate(anchors):
            delta = points - anchor
            triple = coordinates(delta, axis)
            restored = recover(triple, observed[:, j], j < 4, axis) + anchor
            # Compare even the six reports withheld from this view.
            counts = abs(restored[:, None, :] - anchors).max(axis=2)
            if not np.array_equal(observed, counts) or not np.array_equal(
                restored, points
            ):
                raise ValueError("Incompatible receiver records")
            views.append(
                (chart, j, dict(zip(homes, map(tuple, triple.tolist()), strict=True)))
            )
    return homes, views


def admit(names):
    """Require named origins in every view. Projected positions may coincide."""
    homes, _views = frames()
    if len(names) != len(set(names)) or not set(names) <= homes.keys():
        raise ValueError("Each detector must have a distinct shared origin")
    return [homes[n]["versions"] for n in names]


def read(name):
    return json.loads((HERE.parent / name).read_text())


def comparison():
    from ..baryons.guide import PATH
    from ..row_04.panel import GUARD, A, F, H, T, X
    from ..row_30 import wave
    from . import shells

    homes, views = frames()
    pilot = read("echo/survey.json")
    guard = read("row_04/custody.json")
    spectral = read("row_30/wave.json")
    seat = wave.PATH[wave.SENSOR]
    assert admit(wave.PATH) == spectral["registration"]["opening_counts"]
    assert admit(PATH) == read("baryons/ruler.json")["counts"]
    assert [homes[k]["versions"] for k in (*GUARD, T)] == [
        guard["first_versions"][str(k)] for k in (*GUARD, T)
    ]
    assert X in homes and H in homes
    angles = {}
    for arm in spectral["arms"]:
        sharp = wave.invert(arm["sharp"])[1]
        readings = [r["rates"] for r in arm["measurements"]]
        start = wave.signed(readings[0])
        values = []
        for r in readings:
            values.append(
                [
                    round(float(np.angle(wave.signed(r) / start)), 10),
                    round(float(wave.frequency(r)), 10),
                ]
            )
        angles[str(arm["field"])] = {"gap": round(sharp, 10), "phase_frequency": values}

    # A detector comparison uses origin labels carried by the received records.
    # The deliberately lossy control stores only a projected bin on this guide.
    early = guard["fresh_by_launch_colour"]["1"]
    selected = sum(Fraction(p) for seen, _, _, p in early if seen)
    assert selected == Fraction(219, 8192)
    histories = [Fraction(p).limit_denominator(2) for n, p in guard["release"][:4]]
    assert all(
        abs(float(rate) - p) < 3e-12
        for rate, (_, p) in zip(histories, guard["release"][:4], strict=True)
    )
    displacement = pilot["distance"][
        pilot["sites"].index(A - pilot["short_address_base"])
    ][pilot["sites"].index(F - pilot["short_address_base"])]
    results = []
    for chart, receiver, space in views:
        sharp = [p + (1 - p) * (space[F] == space[A]) for p in histories]
        frequency = [site for site in wave.PATH if space[site] == space[seat]]
        assert frequency == [seat]
        results.append(
            {
                "chart": chart,
                "receiver": int(stream.PANEL[receiver]),
                "occupied_bins": len(set(space.values())),
                "F": space[F],
                "A": space[A],
                "A_bin_on_pair": [str(p) for p in sharp],
                "guide_bins": len({space[k] for k in PATH}),
                "wave_sensor": space[seat],
            }
        )
    return {
        "manifest": stream.PIN,
        "origin_count": len(homes),
        "frames": len(results),
        "local_inversions": len(results) * len(homes),
        "checked_counts": len(results) * len(homes) * 7,
        "true_arrival": str(selected),
        "tag_at_A": [str(p) for p in histories],
        "FA_extra_visits": displacement,
        "sensor": seat,
        "detector_inversions": angles,
        "radial_check": shells.report(),
        "views": results,
    }


if __name__ == "__main__":
    print(json.dumps(comparison(), indent=2))
