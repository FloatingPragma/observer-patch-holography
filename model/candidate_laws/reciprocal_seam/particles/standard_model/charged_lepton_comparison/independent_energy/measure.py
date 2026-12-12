"""Compare the frozen six-site weak doublets with the same inventory in two fragments."""

from argparse import ArgumentParser
from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path
import subprocess

import networkx as nx
import numpy as np
from scipy.sparse.linalg import spsolve

from .....openwave.row_13.released_field.frozen_aperture import (
    Aperture,
    PRECISION,
    field_bounds,
)
from ..composite_doublets import archive


HERE = Path(__file__).resolve().parent
PAIR = (1557806856, 1557806859)
COLOURS = (1557806850, 1557806857, 1557806862)
RADIUS = 32
UNIT = 18 * PRECISION**2


def rounded(value):
    return round(float(value), 10)


def source(sites, references, colours, lowers):
    assert len(set([*references, *colours, *lowers])) == 8
    charges = [int(x in references) + int(x in colours) - 3 * int(x in lowers) for x in sites]
    assert sum(charges) == 0
    return np.array(charges, dtype=object)


def parent_trials(sites, references, tips, cuts, dual, upper):
    parents = []
    for cut in cuts:
        colours = cut["colour_owners"]
        bounds = []
        for neutral in tips:
            q = source(sites, references, colours, set(tips) - {neutral})
            lower_work = int(q @ dual @ q)
            upper_work = int(q @ upper @ q)
            assert 0 < lower_work <= upper_work
            bounds.append((lower_work, upper_work))
        by_cost = sorted(a for a, _ in bounds)
        # A vector with three coordinates summing to zero puts at most 2/3
        # of its norm at any address. This also holds with unresolved records.
        lower = Fraction(2 * by_cost[0] + by_cost[1], 3 * UNIT)
        spread = Fraction(by_cost[-1] - min(b for _, b in bounds), UNIT)
        assert spread > 0
        parents.append({
            "colour_sites": colours,
            "minimum_field_work_bounds_by_neutral_tip": [
                [rounded(a / UNIT), rounded(b / UNIT)] for a, b in bounds
            ],
            "integer_bounds": bounds,
            "any_weak_doublet_lower": str(lower),
            "equal_moduli_chiral_lower": str(Fraction(sum(by_cost), 3 * UNIT)),
            "longitudinal_span_lower": str(spread),
        })
    return parents


def split_field(graph, charges, nodes, edges):
    """Trial flux for the mean of the two native outcomes. Enforce divergence exactly."""
    index = {x: i for i, x in enumerate(nodes)}
    demand = np.array([charges.get(x, 0) for x in nodes], dtype=np.int64)
    assert demand.sum() == 0
    laplacian = nx.laplacian_matrix(graph, nodelist=nodes).astype(float).tocsc()
    potential = spsolve(laplacian[1:, 1:], demand[1:])
    values = [0, *map(round, potential)]
    flux = {}
    residual = dict(zip(nodes, map(int, demand)))
    for a, b in edges:
        f = values[index[a]] - values[index[b]]
        flux[a, b] = f
        residual[a] -= f
        residual[b] += f
    for parent, child in reversed(list(nx.bfs_edges(graph, nodes[0], sort_neighbors=sorted))):
        delta = residual[child]
        flux[min(parent, child), max(parent, child)] += delta if child < parent else -delta
        residual[parent] += delta
    for x in nodes:
        total = sum(flux[x, y] if x < y else -flux[y, x] for y in graph[x])
        assert total == charges.get(x, 0)
    return [flux[a, b] for a, b in edges]


def replay(collider, chart, trials):
    reader = HERE / "replay.mjs"
    data = json.dumps({**chart, "trials": trials})
    proc = subprocess.run(["node", str(reader), str(collider)], input=data,
                          stdout=subprocess.PIPE, check=True, text=True)
    return json.loads(proc.stdout)


def measure(run, collider):
    reread = json.loads((archive.HERE / "archive.json").read_bytes())
    flight = archive.LAW / "openwave/row_02/electron_weighing/free_scale/words.json"
    fixture = json.loads(flight.read_bytes())
    sites, references = fixture["sites"], fixture["colour_owners"]
    graph, pins, records = archive.survey(run, sites)
    total, hits = archive.catalogue(graph, records)
    tips = pins[reread["hub"]]
    assert tips == reread["weak_owners_in_native_slot_order"]
    assert total == reread["connected_six_site_supports"]
    cuts = reread["colour_dressings"]
    assert hits == [tuple(sorted([*tips, *cut["colour_owners"]])) for cut in cuts]
    assert graph.has_edge(*PAIR)
    assert nx.is_connected(graph.subgraph([*PAIR, *COLOURS]))
    aperture = Aperture(run)
    for tip in tips:
        assert all(other not in aperture.peers(tip) for other in (*PAIR, *COLOURS))
    extended, exits = aperture.graph(sites, RADIUS)
    nodes = sorted(extended)
    edges = sorted(tuple(sorted(edge)) for edge in extended.edges)
    dual, upper, scope = field_bounds(extended, exits, sites)
    parents = parent_trials(sites, references, tips, cuts, dual, upper)
    smallest = min(Fraction(p["any_weak_doublet_lower"]) for p in parents)
    chiral = min(Fraction(p["equal_moduli_chiral_lower"]) for p in parents)
    trials = []
    bounds = []
    for tip in tips:
        q1, q2 = [source(sites, references, COLOURS, (tip, x)) for x in PAIR]
        mean = {x: int(a + b) * (PRECISION // 2) for x, a, b in zip(sites, q1, q2)}
        field = split_field(extended, mean, nodes, edges)
        # The strict column retains a common colour and coin reference.
        # Its two fields differ by three thirds on the birth link only.
        work = Fraction(sum(x * x for x in field), UNIT) + Fraction(1, 8)
        trials.append({"single": tip, "scaled_mean_flux": field})
        bounds.append(work)
    chart = {"edges": edges, "scale": PRECISION, "pair": PAIR,
             "colours": COLOURS, "references": references}
    controls = replay(collider, chart, trials)
    assert [Fraction(t["work"]) for t in controls["splits"]] == bounds
    assert max(bounds) < smallest
    assert max(bounds) < chiral
    # Check the release comparison at the *original* apparatus endpoints as well.
    old = json.loads((archive.HERE / "readings.json").read_bytes())
    assert references == old["held_reference_owners"]
    assert controls["wasm_sha256"] == old["wasm_sha256"]
    assert controls["electric_reader_sha256"] == old["electric_reader_sha256"]
    assert old["manifest_sha256"] == reread["manifest_sha256"] == archive.MANIFEST
    return {
        "release": reread["release"], "run": run.name, "manifest_sha256": archive.MANIFEST,
        "contacts_digest_sha256": sha256(json.dumps(edges).encode()).hexdigest(),
        "archive_region": {"radius_from_fixed_32_owners": RADIUS, **scope},
        "weak_tips_in_slot_order": tips, "reference_colour_sites": references,
        "unit": "sum of squared signed fluxes in thirds / 18 at zero opening magnetic field",
        "integer_bounds_denominator": UNIT, "joined": parents,
        "separated_neutral_pair": PAIR, "separated_neutral_colours": COLOURS,
        "collider": controls,
        "smallest_weak_doublet_lower": rounded(smallest),
        "smallest_equal_moduli_lower": rounded(chiral),
        "largest_split_trial": rounded(max(bounds)),
        "all_doublets_minus_split_lower": str(smallest - max(bounds)),
        "equal_moduli_minus_split_lower": str(chiral - max(bounds)),
    }


if __name__ == "__main__":
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("run", type=Path)
    cli.add_argument("collider", type=Path)
    args = cli.parse_args()
    print(json.dumps(measure(args.run, args.collider), indent=2))
