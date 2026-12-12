"""Operational optical area around two strict-birth apertures on the registered complete spheres."""

import argparse
from collections import Counter
import json
from pathlib import Path

import numpy as np
import sympy as sp

from ..consensus_code.instrument import (
    JOURNALS,
    enroll,
    ordering,
    release,
    require,
    run,
)
from ..consensus_code.optics import backgrounds, collider
from .probe import acquire, DIVISIONS, PROFILES
from .ring import outside

HERE = Path(__file__).resolve().parent


def fan(labels, f):
    """Consecutive distinct spokes of a face, from the oriented corner reports.

    A triangle with two copies of f contributes zero. The reverse dart
    identity makes the first and last spoke multisets agree.
    """
    for tri in labels.reshape(-1, 3):
        if list(tri).count(f) == 1:
            i = list(tri).index(f)
            yield int(tri[(i + 1) % 3]), int(tri[(i + 2) % 3])


def unfold(chart, center):
    """Pin the outer ring without using a wave gain or the stock reading."""
    labels = chart.native
    hubs = list(map(int, labels[3 * center : 3 * center + 3]))
    pts = dict(zip(hubs, [(0, 0), (1, 0), (0, 1)], strict=True))
    for f in hubs:
        p, q = pts[f]
        ring = dict(fan(labels, f))
        require(len(ring) == 6, "Central chart is not locally triangular")
        i = next(g for g in ring if g in pts)
        for _ in range(6):
            x, y = pts[i]
            # Positive 60° rotation in oblique axes.
            j = ring[i]
            point = (p - (y - q), q + (x - p) + (y - q))
            require(pts.setdefault(j, point) == point, "Inconsistent pin")
            i = j
    require(len(pts) == 12, "Outer ring does not have nine pins")
    return pts


def harmonic(chart, center):
    """Prescribe the outer ring, then solve the interior zero-drift equations."""
    base = unfold(chart, center)
    group = dict(zip(map(int, chart.native), map(int, chart.face), strict=True))
    at_center = list(map(int, chart.face[3 * center : 3 * center + 3]))
    hubs = sorted(set(at_center))
    outer = sorted({group[g] for g in base} - set(hubs))
    coords = {}
    for f in outer:
        pts = [sp.Matrix(p) for g, p in base.items() if group[g] == f]
        coords[f] = sum(pts, sp.zeros(2, 1)) / len(pts)
    L = (chart.C.T @ chart.C).toarray().astype(int)
    A = sp.Matrix(L[np.ix_(hubs, hubs)].tolist())
    B = sp.Matrix(L[np.ix_(hubs, outer)].tolist())
    solutions = -A.inv() * B * sp.Matrix([list(coords[f]) for f in outer])
    coords.update({f: solutions[i, :].T for i, f in enumerate(hubs)})
    return coords, at_center, L


def area(chart, f, coords, L, stepper, banks):
    """Reconstruct the local quadratic form before checking the incidence prediction."""
    neighbours = sorted(map(int, np.flatnonzero(L[f] < 0)))
    offsets = {j: coords[j] - coords[f] for j in neighbours}
    gamma, record = acquire(chart, stepper, f, offsets, banks)

    triangles = list(fan(chart.face, f))
    spokes = Counter(i for i, _ in triangles)
    # Duplicate spokes arising from collapsed triangles can have zero fan
    # area but still carry kinetic response. Restore them as self-pairs.
    mult = Counter({j: int(-L[f, j]) for j in neighbours})
    require(spokes == Counter(j for _, j in triangles) and spokes <= mult, "Bad fan")
    triangles.extend((j, j) for j in (mult - spokes).elements())
    terms = [sp.Matrix.hstack(offsets[i], offsets[j]).det() for i, j in triangles]
    require(min(terms) >= 0 and sum(terms) > 0, "Folded coordinates")
    wedge = sum(terms)
    inferred = wedge / (6 * sp.sqrt(gamma.det()))
    unit_density = 1 / sp.sqrt(gamma.det())

    # The following cross-checks use the model away from the readout.
    mass = sp.Rational(int(chart.area6[f]), 6)
    M = sum((mult[j] * z * z.T for j, z in offsets.items()), sp.zeros(2))
    require(18 * mass * gamma == M, "Wrong impulse or wave gain")
    require(inferred <= 6 * mass, "Fan inequality")
    record.update(
        face=f,
        waveform_mass=str(mass),
        spokes=triangles,
        chart_area=str(wedge / 6),
        area=str(inferred),
        area_squared=str(inferred**2),
        optical_density=str(unit_density),
    )
    return record


def open_all(wiring, center):
    mask = wiring["enrolled"].copy()
    mask[center] = True
    mask[wiring["peers"][center], wiring["back"][center]] = True
    return wiring | dict(enrolled=mask)


def panel(level, center, archive):
    build, Stepper, _ = collider()
    wiring, _ = release(level, center, archive)
    peers = ordering(wiring, center, 0)
    panels = []
    remote = None
    for k in (None, 0, 1, 2):
        control = k is None
        closed = None if control else peers[k]
        data = open_all(wiring, center) if control else enroll(wiring, center, closed)
        chart = build(data, observer=center)
        coords, hubs, L = harmonic(chart, center)
        banks = (
            [np.zeros(chart.S)] if control else backgrounds(chart, center, peers, k)[0]
        )
        stepper = Stepper(chart)
        markers = hubs[2:] + hubs[:2]
        shots = None
        if not control:
            protocol, shots, (single, rho, forecast) = outside(
                chart, center, coords, markers, stepper, banks
            )
            require(remote is None or remote == protocol, "Changed outside reading")
            remote = protocol
            require(single == k and rho == sp.Rational(1, 9), "Wrong blind recovery")
        cells = [area(chart, f, coords, L, stepper, banks) for f in sorted(set(hubs))]
        if not control:
            for slot, f in enumerate(markers):
                z, g = forecast[int(slot != single)]
                record = next(row for row in cells if row["face"] == f)
                xx, xy, yy = map(sp.Rational, record["gamma"])
                require(
                    coords[f] == z and g == sp.Matrix([[xx, xy], [xy, yy]]),
                    "Missed local transfer",
                )
        panels.append(
            dict(
                closed=closed,
                backgrounds=len(banks),
                opposite_faces=markers,
                outside_oriented_counts=shots,
                coordinates={str(f): list(map(str, coords[f])) for f in sorted(coords)},
                cells=cells,
            )
        )
    return dict(
        level=level,
        owners=wiring["owners"],
        center=center,
        priority=peers,
        unchanged_outside_protocol=remote,
        panels=panels,
    )


def experiment(archive=None):
    _, _, digests = collider()
    return dict(
        release=run.RELEASE,
        manifests=run.MANIFESTS,
        journals=JOURNALS,
        ldc_sha256=digests,
        divisions_per_charge_third=DIVISIONS,
        profiles=PROFILES,
        surveys=[panel(level, center, archive) for level, center in ((1, 59), (2, 22))],
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path, help="mounted observations directory")
    parser.add_argument("--emit", action="store_true")
    args = parser.parse_args()
    text = json.dumps(experiment(args.archive), indent=2) + "\n"
    if args.emit:
        print(text, end="")
    else:
        require(text == (HERE / "readings.json").read_text(), "Survey replay changed")
        print(
            "Verified 18 local wave surveys, signed launches and held directional probes."
        )


if __name__ == "__main__":
    main()
