"""Test the gateway-local Gauss premise on the held optical sign response."""

import argparse
from collections import deque
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from model.experiments.mamenas_visser_formation.reader import peer
from .....gravity_geometry.row28_level.level202_gateway import check
from .. import photon_routes_held as held
from .. import photon_routes_replay as routes


OUT = Path(__file__).with_name("receipt.json")
RESOLUTION = 1e-8


def incidence(vertices, edges):
    order = {address: index for index, address in enumerate(vertices)}
    matrix = np.zeros((len(vertices), len(edges)), dtype=int)
    for edge, (a, b) in enumerate(edges):
        matrix[order[a], edge], matrix[order[b], edge] = 1, -1
    return matrix


def path_without_response(cfg, first, last, support):
    """Find the shortest dark return around the two registered leaf edges."""
    ancestors = {first: (None, 0)}
    queue = deque([first])
    while queue:
        here = queue.popleft()
        before, depth = ancestors[here]
        if here == last:
            path = [here]
            while before is not None:
                path.append(before)
                before = ancestors[before][0]
            return list(reversed(path))
        if depth == 12:
            continue
        for slot in range(3):
            there, back = peer(cfg, 202, here, slot)
            assert peer(cfg, 202, there, back) == (here, slot)
            if frozenset((here, there)) not in support and there not in ancestors:
                ancestors[there] = (here, depth + 1)
                queue.append(there)
    raise ValueError("No geometric return within twelve contacts")


def topology():
    census = json.loads(routes.CENSUS.read_bytes())
    assert census["maximum_active_degree_each_core_and_first_collar"] == 1
    owners = census["enrolled_owners"]
    addresses = [int(o["address"]) for o in owners]
    row_at = {int(o["address"]): o["row"] for o in owners}
    aperture = {i for i, o in enumerate(owners) if o["role"] in ("donor", "receiver")}
    (live,) = [i for i, e in enumerate(census["enrolled_links"]) if set(e[:2]) == aperture]
    exits = [i for i, e in enumerate(census["enrolled_links"]) if len(set(e[:2]) & aperture) == 1]
    tracked = [live, *exits]
    all_edges = [(addresses[a], addresses[b]) for a, b, *_ in census["enrolled_links"]]
    edges = [all_edges[i] for i in tracked]
    source = next(addresses[i] for i in aperture if owners[i]["role"] == "donor")
    receiver = next(addresses[i] for i in aperture if owners[i]["role"] == "receiver")
    vertices = sorted({a for edge in edges for a in edge})
    leaves = set(vertices) - {source, receiver}
    assert len(vertices) == 6 and len(leaves) == 4

    path = check.HERE / "inputs.json"
    certificate = json.loads(path.read_bytes())
    check.verify_inputs(certificate)
    cfg = {"root_neighbor": certificate["root_neighbors"],
           "root_reciprocal_slot": certificate["root_reverse_slots"]}
    leaf_details = {}
    for leaf in sorted(leaves):
        incident = [edge for edge in edges if leaf in edge]
        assert len(incident) == 1
        neighbor = next(a for a in incident[0] if a != leaf)
        other = {peer(cfg, 202, leaf, slot)[0] for slot in range(3)}
        assert neighbor in other and len(other) == 3
        leaf_details[row_at[leaf]] = sorted(other - {neighbor})
    for middle in (source, receiver):
        assert {peer(cfg, 202, middle, slot)[0] for slot in range(3)} == {
            next(a for a in e if a != middle) for e in edges if middle in e
        }

    start, end = sorted(a for a in leaves if any(a in e and receiver in e for e in edges))
    support = {frozenset(edge) for edge in edges}
    path_back = path_without_response(cfg, end, start, support)
    cycle = [(start, receiver), (receiver, end), *zip(path_back, path_back[1:])]
    records = sorted({a for edge in cycle for a in edge})
    boundary = incidence(records, cycle)
    forward = np.full(len(cycle), .25)
    np.testing.assert_array_equal(boundary @ forward, np.zeros(len(records)))
    np.testing.assert_array_equal(boundary @ -forward, np.zeros(len(records)))
    truncate = np.array([frozenset(edge) in support for edge in cycle]) * forward
    assert np.max(abs(boundary @ truncate)) == .25
    return {
        "oriented_gateways_by_enrolled_row": [[row_at[a], row_at[b]] for a, b in edges],
        "vertex_order_by_enrolled_row": [row_at[a] for a in vertices],
        "exterior_leaf_rows": sorted(leaf_details),
        "dark_return_neighbor_addresses_by_leaf_row": {
            str(row): [str(address) for address in neighbors] for row, neighbors in leaf_details.items()
        },
        "ordinary_incidence": incidence(vertices, edges).tolist(),
        "geometry_control": {
            "geometry_inputs_sha256": sha256(path.read_bytes()).hexdigest(),
            "oriented_cycle_addresses": [[str(a), str(b)] for a, b in cycle],
            "number_of_edges_outside_five_gateway_support": len(cycle) - 2,
            "supplied_flow_per_edge": .25,
            "whole_cycle_forward_and_reverse_max_abs_boundary": [0., 0.],
            "omitting_the_dark_returns_max_abs_boundary": .25,
        },
    }, tracked, len(all_edges)


def run():
    layout, tracked, edge_count = topology()
    census = json.loads(routes.CENSUS.read_bytes())
    enrolled_rows = [owner["row"] for owner in census["enrolled_owners"]]
    clock_indices = [enrolled_rows.index(row) for row in layout["vertex_order_by_enrolled_row"]]
    design = json.loads(held.DESIGN.read_bytes())
    for name, path in (("route_census_sha256", routes.CENSUS),
                       ("archived_ranges_sha256", routes.SOURCE),
                       ("exploratory_response_sha256", routes.RESULT)):
        assert sha256(path.read_bytes()).hexdigest() == design["source"][name]
    starts = tuple(s - 1 for s in design["held_parked_sweeps"])
    assert not set(starts) & set(routes.IMPULSES)
    matrix = np.asarray(layout["ordinary_incidence"])
    leaves = [layout["vertex_order_by_enrolled_row"].index(row) for row in layout["exterior_leaf_rows"]]
    assert np.linalg.matrix_rank(matrix) == 5
    dark = sorted(set(range(edge_count)) - set(tracked))
    records = []
    metrics = {"different_hard_bank_appointments": 0,
               "nonzero_hard_bank_boundary_appointments": 0,
               "resolved_conditional_edge_appointments": 0,
               "resolved_conditional_boundary_appointments": 0,
               "largest_abs_conditional_leaf_boundary": 0.,
               "largest_required_dark_return_per_contact": 0.}

    def observe(**row):
        baseline = row["native"]
        mutant = row["parked"]
        p, q = row["probabilities"], row["parked_probabilities"]
        np.testing.assert_array_equal(baseline[dark], mutant[dark])
        np.testing.assert_array_equal(p[dark], q[dark])
        bank = np.array([int(mutant[i]).bit_count() - int(baseline[i]).bit_count()
                         for i in tracked])
        masks = int(np.count_nonzero(baseline[tracked] ^ mutant[tracked]))
        assert masks == np.count_nonzero(bank)
        delta = (q-p)[tracked]
        loads = matrix @ delta
        hard_loads = matrix @ bank
        np.testing.assert_allclose(loads.sum(), 0., atol=2e-15, rtol=0)
        assert hard_loads.sum() == 0
        # Use an explicit support cut for the active bridge: the donor and
        # its two leaves have the bridge as their single outward edge.
        bridge_cut = np.flatnonzero(matrix[:, 0] == 1).tolist()
        for column in range(1, 5):
            if matrix[bridge_cut[0], column]:
                bridge_cut.extend(x for x in np.flatnonzero(matrix[:, column]) if x not in bridge_cut)
        np.testing.assert_allclose(loads[bridge_cut].sum(), delta[0], atol=2e-15, rtol=0)
        hard = bool(masks)
        assert hard == bool(hard_loads.any())
        metrics["different_hard_bank_appointments"] += hard
        metrics["nonzero_hard_bank_boundary_appointments"] += bool(hard_loads.any())
        metrics["resolved_conditional_edge_appointments"] += bool(np.max(abs(delta)) > RESOLUTION)
        metrics["resolved_conditional_boundary_appointments"] += bool(np.max(abs(loads)) > RESOLUTION)
        peak = float(np.max(abs(loads[leaves])))
        metrics["largest_abs_conditional_leaf_boundary"] = max(
            metrics["largest_abs_conditional_leaf_boundary"], peak)
        metrics["largest_required_dark_return_per_contact"] = max(
            metrics["largest_required_dark_return_per_contact"], peak/2)
        records.append({
            "parked_sweep": row["start"], "subsequent_appointments": row["lag"],
            "source_change_in_negative_counts_by_link": bank.tolist(),
            "hard_count_boundary": hard_loads.tolist(),
            "source_change_in_negative_probability_by_link": np.round(delta, 10).tolist(),
            "conditional_boundary": np.round(loads, 10).tolist(),
            "unperturbed_observer_clock_visits": [round(float(row["clocks"][i]), 8) for i in clock_indices],
        })

    result = routes.run(starts, record_booking=observe)
    assert len(records) == 320 and metrics["different_hard_bank_appointments"] > 0
    assert result["exterior_terminal_bit_and_probability_changes"] == 0
    return {"support_and_control": layout, "metrics": {
                key: round(value, 10) if isinstance(value, float) else value
                for key, value in metrics.items()
            },
            "design_sha256": sha256(held.DESIGN.read_bytes()).hexdigest(),
            "original_comparison_bits_verified": result["original_distinct_comparison_bits_checked"],
            "original_terminal_bits_verified": result["original_terminal_bits_checked"],
            "appointments": records}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    report = run()
    if parser.parse_args().write:
        OUT.write_text(json.dumps(report, indent=2, allow_nan=False) + "\n")
    elif report != json.loads(OUT.read_text()):
        raise SystemExit("Optical gateway Gauss readings differ from the deposited receipt")
    print(report["metrics"])
