"""Release a neutral matter wave through the seams carrying an independently weighed field."""

import argparse
from dataclasses import replace
import json
from pathlib import Path

import networkx as nx
import numpy as np
from scipy.linalg import expm

from model.experiments.joined_seam.replay import KAPPA
from ....electric import CHARGE_THIRDS, ElectricField, repair_terms, swap_term
from ...row_29.finite_pulse import STEP, edge, sides
from ...row_29.spatial_carrier import camera_charts, prepare_wave, source
from ..agreed_records.replay import (
    ARCHIVE,
    MANIFESTS,
    enrolled_graph,
    mounted_rows,
    require,
)
from ..neutral_field_source.closed_loop import energy

HERE = Path(__file__).resolve().parent
FACE_KEYS = ((3, -1), (3, -2), (4, -3), (5, -4), (6, -4))
EXPOSURES = (0.0, 0.25, 0.5, 1.0, 2.0)


def generator(edges, sites, field):
    index = {a: i for i, a in enumerate(sites)}
    h = np.zeros((len(sites), len(sites)))
    for a, b in edges:
        flux = field.read(a, b)
        for left, right in ((4, 4), (0, 4), (4, 0)):
            term = swap_term(left, right, flux)
            require(
                (term.left, term.right, term.flux, term.amplitude)
                == (right, left, flux, 1),
                "A neutral hole hop wrote a field mark",
            )
            (quiet,) = repair_terms(left, right, flux)
            require(
                (quiet.left, quiet.right, quiet.flux) == (left, right, flux),
                "Unplanned primary",
            )
        i, j = index[a], index[b]
        h[i, i] += KAPPA + 0.5
        h[j, j] += KAPPA + 0.5
        h[i, j] -= 0.5
        h[j, i] -= 0.5
    return h


def readings(h, launch):
    initial = np.eye(len(h))[:, launch]
    histories = np.array([abs(expm(-1j * t * h) @ initial) ** 2 for t in EXPOSURES])
    require(np.allclose(histories.sum(axis=1), 1), "The load readers lost probability")
    return histories


def run(archive):
    row = mounted_rows(archive, 7904)
    neighbors = enrolled_graph(row)
    _, charts = camera_charts()
    full = charts["archived_enrollment"]
    chart = replace(full, faces={k: full.faces[k] for k in FACE_KEYS})
    faces = list(chart.faces.values())
    edges = sorted({edge(*pair) for face in faces for pair in sides(face)})
    graph = nx.from_edgelist(edges)
    sites = sorted(graph)
    require(
        all(
            b in neighbors(a).values() and a in neighbors(b).values() for a, b in edges
        ),
        "Matter wave used an unenrolled seam",
    )
    park, stocks, routes, _ = source(chart)
    require(
        all(stocks[a] == 4 for a in sites),
        "An unrelated charged resident is inside the probe corridor",
    )
    for approach, ring in routes.values():
        itinerary = (
            approach + list((*ring[1:], ring[0])) + list(reversed(approach[:-1]))
        )
        require(
            all(b in neighbors(a).values() for a, b in zip(itinerary, itinerary[1:])),
            "A field source used an unenrolled seam",
        )
    fields = [
        prepare_wave(chart, park, stocks, routes, {FACE_KEYS[0]: k}) for k in (0, 1, 2)
    ]
    work = [energy(f, chart.edges) - energy(park, chart.edges) for f in fields]
    require(
        work == [0, 27, 108] and CHARGE_THIRDS[0] == CHARGE_THIRDS[4] == 0,
        "Unmatched work or probe charge",
    )
    h = [generator(edges, sites, f) for f in fields]
    require(
        all(np.array_equal(x, h[0]) for x in h), "Neutral propagation generator changed"
    )
    ring_edges = [edge(*pair) for pair in sides(faces[0])]
    ring = generator(ring_edges, sorted(faces[0]), fields[1])
    bands = np.linalg.eigvalsh(ring)
    target = sorted(2 * KAPPA + 1 - np.cos(k * np.pi / 3) for k in range(6))
    require(np.allclose(bands, target), "Independent ring calibration failed")
    zero_distance = set(faces[0])
    dist = nx.multi_source_dijkstra_path_length(graph, zero_distance, weight=None)
    trials = []
    for ring_at_launch in (faces[2], faces[4]):
        home = min(ring_at_launch, key=lambda a: (dist[a], a))
        outcomes = [readings(x, sites.index(home)) for x in h]
        for p in outcomes[1:]:
            require(
                np.array_equal(p, outcomes[0]),
                "Source affected the neutral position reader",
            )
        cut = [e for e in edges if home not in e]
        stopped = readings(generator(cut, sites, fields[1]), sites.index(home))
        visits = sum(outcomes[0][-1][sites.index(a)] for a in graph[home])
        require(
            outcomes[0][-1, sites.index(home)] < 0.999
            and abs(1 - stopped[-1, sites.index(home)]) < 1e-12
            and visits > 0,
            "The held opening cannot resolve departure",
        )
        trials.append(
            dict(
                home=home,
                source_range_in_open_bonds=dist[home],
                same_recipient_probabilities_all_source_arms=True,
                reader_probabilities=[
                    [round(float(y), 12) for y in pp] for pp in outcomes[0]
                ],
                probability_still_home=round(
                    float(outcomes[0][-1, sites.index(home)]), 12
                ),
                bonds_closed_probability_still_home=round(
                    float(stopped[-1, sites.index(home)]), 12
                ),
            )
        )
    # Independent holographic route. Read the kick at all private seams for five
    # distinct prepared unit circulations. Invert the incidence matrix to obtain
    # the restoring operator; its square root would be the bulk harmonic map.
    incidence = np.zeros((len(edges), len(faces)), dtype=int)
    for j, face in enumerate(faces):
        for a, b in sides(face):
            incidence[edges.index(edge(a, b)), j] = 1 if a < b else -1
    raw = []

    def change(reference):
        active = ElectricField(
            edges, {e: reference.read(*e) for e in edges}, faces=faces
        )
        active.step(STEP)
        return [active.read(*e) - reference.read(*e) for e in edges]

    blank = change(park)
    for key in FACE_KEYS:
        loaded = prepare_wave(chart, park, stocks, routes, {key: 1})
        measured = change(loaded)
        raw.append(
            [
                float(-(a - b) / (3 * STEP**2))
                for a, b in zip(measured, blank, strict=True)
            ]
        )
    restored = np.linalg.lstsq(incidence, np.array(raw).T, rcond=None)[0]
    gram = incidence.T @ incidence
    require(
        np.array_equal(np.array(raw).T, incidence @ gram)
        and np.allclose(restored, gram),
        "Exterior flux readers fail to recover the restoring law",
    )
    eigen = np.linalg.eigvalsh(gram)
    ratios = np.sqrt(eigen[[0, -1]])
    require(
        ratios[1] - ratios[0] > 0.4,
        "Harmonic-extension discriminator lacks spectral resolution",
    )
    return dict(
        manifest_sha256=MANIFESTS["level202-r7904"],
        ring_keys=FACE_KEYS,
        sites=sites,
        edges=edges,
        exposures=EXPOSURES,
        source_energy=list(map(str, work)),
        neutral_ring_calibration=list(map(lambda x: round(float(x), 12), bands)),
        releases=trials,
        face_restoring_matrix=gram.tolist(),
        held_unit_kick_readings=raw,
        gains_required_if_square_root=[round(float(x), 12) for x in ratios],
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path, default=ARCHIVE)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    out = json.dumps(run(args.archive), indent=2) + "\n"
    if args.verify:
        require(
            out == (HERE / "mobile.json").read_text(), "Mobile probe receipt changed"
        )
        print(
            "Verified the loaded circuit, mobile neutral probe, blocked control and five restoring kicks."
        )
    else:
        print(out, end="")
