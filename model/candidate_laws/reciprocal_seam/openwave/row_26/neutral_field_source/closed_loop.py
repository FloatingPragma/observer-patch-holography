"""Store field energy with exactly the same material and keep an independent probe active."""

from dataclasses import replace
from fractions import Fraction as Q
from hashlib import sha256

import networkx as nx

from ....electric import ElectricField
from ....observer_tests.causality.observer_past import checked_preparation
from ...row_29.finite_pulse import STEP, sides, edge
from ...row_29.spatial_carrier import NEIGHBORS, camera_charts, prepare_wave, source
from ..signed_loop import require


RINGS = ((3, -1), (4, -3), (6, -4))


def energy(field, seams):
    return sum((Q(field.read(*e)) ** 2 for e in seams), Q(0)) / 2


def store(chart, active, row, neighbors):
    _, charts = camera_charts()
    calibrated = charts["archived_enrollment"]
    rings = [calibrated.faces[k] for k in RINGS]
    optical = {edge(*e) for k in active for e in sides(chart.faces[k])}
    all_seams = set(chart.edges)
    plans = replace(chart, faces={k: calibrated.faces[k] for k in [*active, *RINGS]})
    park, stocks, routes, _ = source(plans)
    support = set()
    operations = []
    for key, ring in zip(RINGS, rings, strict=True):
        approach, tour = routes[key]
        path = approach + list((*tour[1:], tour[0])) + list(reversed(approach[:-1]))
        require(
            len(ring) == 6 and not (optical & {edge(*e) for e in sides(ring)}),
            "Storage and optical faces share a seam",
        )
        require(
            all(park.read(*e) == 0 for e in sides(ring)), "Biased storage reference"
        )
        for a, b in zip(path, path[1:]):
            require(
                b in neighbors(a).values() and a in neighbors(b).values(),
                "Unenrolled closed tour",
            )
        support.update(path)
        operations.append(path)
    # Verify each named station on its original mounted acquisition as well as
    # each reciprocal service along our newly booked tour.
    tested = sha256()
    for a in sorted(support):
        checked_preparation(a, row, neighbors)
        tested.update(a.to_bytes(8, "little") + row(a)[1].tobytes())
    selected = {}
    for name, settings in (
        ("blank", {}),
        ("source", {RINGS[0]: 1}),
        ("near", {RINGS[1]: 1}),
        ("far", {RINGS[2]: 1}),
        ("near_pair", {RINGS[0]: 1, RINGS[1]: 1}),
        ("far_pair", {RINGS[0]: 1, RINGS[2]: 1}),
    ):
        field = prepare_wave(plans, park, stocks, routes, settings)
        selected[name] = field
        require(field.divergence() == park.divergence(), "Final charge records changed")
    u0 = energy(park, all_seams)
    excess = {k: energy(f, all_seams) - u0 for k, f in selected.items()}
    require(
        excess
        == {
            "blank": 0,
            "source": 27,
            "near": 27,
            "far": 27,
            "near_pair": 54,
            "far_pair": 54,
        },
        "The closed work tours give a different field payment",
    )
    # Ranges refer to the enrolled reporting chart. Missing faces can
    # increase a range relative to a complete ideal triangular grid.
    dual = nx.Graph()
    rims = {k: {edge(*e) for e in sides(v)} for k, v in calibrated.faces.items()}
    for k, edges in rims.items():
        for u, v in NEIGHBORS:
            other = (k[0] + u, k[1] + v)
            if other in rims and edges & rims[other]:
                dual.add_edge(k, other)
    paths = [nx.shortest_path(dual, RINGS[0], k) for k in RINGS[1:]]
    require(
        [len(path) - 1 for path in paths] == [2, 4], "Different enrolled face distances"
    )
    # Releasing only the once-parked storage face turns the reported 18
    # thirds of circulation into a -6 magnetic reading on its first step.
    ring = rings[0]
    released = ElectricField(
        all_seams, {e: selected["source"].read(*e) for e in all_seams}, faces=[ring]
    )
    released.step(STEP)
    response = released._magnetic[ring]
    require(response == -6, "Opening the storage face failed to release its field")
    check_seams = sorted(
        {edge(a, b) for path in operations for a, b in zip(path, path[1:])}
    )
    job = {
        "edges": check_seams,
        "initial": [[*e, str(park.read(*e))] for e in check_seams],
        "stocks": {a: stocks[a] for a in support},
        "operations": operations,
        "stored_face": ring,
    }
    info = {
        "source_and_test_face_keys": RINGS,
        "six_owners_per_face": rings,
        "mounted_tour_owners_sha256": tested.hexdigest(),
        "certified_face_paths": paths,
        "excess_electric_storage": {k: str(v) for k, v in excess.items()},
        "connected_field_work_near_far": [
            str(excess["near_pair"] - excess["source"] - excess["near"]),
            str(excess["far_pair"] - excess["source"] - excess["far"]),
        ],
        "source_oriented_flux_changes": [
            str(selected["source"].read(*e) - park.read(*e)) for e in sides(ring)
        ],
        "opened_source_face_first_magnetic": str(response),
        "all_final_material_stocks_restored": True,
    }
    return info, job, selected["source"], stocks
