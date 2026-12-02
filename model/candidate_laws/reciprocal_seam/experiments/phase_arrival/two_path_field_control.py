"""Test the two-range speed estimator on an instrumented Level 202 patch.

The release supplies the enrolled gateways. The signed field, flux detector,
immediate transponder and synchronous layers are experimental control inputs.
Run as a Python module from the RER root with the Level 202 material directory.
"""
import argparse
import json
from fractions import Fraction
from pathlib import Path

from ...openwave.row_30.cross_level import RUNS, enrolled_graph, level202_rows
from .reference_field import CUTOFF, opposite_source_contrast, relay_distances


REFLECTORS = (1597151106, 1597151115)
WINDOW = 6
PATCH_RADIUS = 9
RESULT = Path(__file__).with_name("two-path-field-control.json")


def enrolled_patch(home, neighbors):
    owners = {home}
    frontier = {home}
    for _ in range(PATCH_RADIUS):
        frontier = {v for u in frontier for v in neighbors(u).values()} - owners
        owners.update(frontier)
    addresses = sorted(owners)
    index = {v: i for i, v in enumerate(addresses)}
    graph = [[index[v] for v in neighbors(u).values() if v in index] for u in addresses]
    return addresses, index, graph


def first_read(series, receiver, threshold):
    for layer, snapshot in enumerate(series[:WINDOW + 1]):
        if abs(snapshot[receiver]) > threshold:
            return {"layer": layer, "signed_contrast": str(snapshot[receiver])}
    return None


def speed_ratio(reference, echoes):
    if None in echoes:
        return None
    return str(Fraction(reference[1] - reference[0], echoes[1] - echoes[0]))


def run(material):
    receipt = json.loads((RUNS / "level202-r3000/level202-central.json").read_text())
    home_address = int(receipt["observer_native_address"]) - int(receipt["key_offset_base"])
    enrolled = enrolled_graph(level202_rows(material, receipt))
    addresses, index, graph = enrolled_patch(home_address, enrolled)
    edges = [(i, j) for i, peers in enumerate(graph) for j in peers if i < j]
    home = index[home_address]
    targets = [index[address] for address in REFLECTORS]

    # Flood a Boolean marker independently from the launcher and each reflector.
    distances = {origin: relay_distances(graph, [origin]) for origin in [home, *targets]}
    reference = [distances[home][v] + distances[v][home] for v in targets]
    if reference != [2, 4]:
        raise ValueError("Registered near/far endpoints changed")
    near, far = targets
    middle = set(graph[home]).intersection(graph[far])
    if near not in graph[home] or middle != {index[1597151113]}:
        raise ValueError("First-front paths differ from the registered tag paths")
    paths = [[home_address, REFLECTORS[0]], [home_address, addresses[middle.pop()], REFLECTORS[1]]]

    def dipole_anchor(emitter, meters):
        # The second pole sits farther away, avoiding cancellation at the front.
        return min(n for n in graph[emitter]
                   if all(distances[m][n] > distances[m][emitter] for m in meters))

    launch = (home, dipole_anchor(home, targets))
    returns = [(v, dipole_anchor(v, [home])) for v in targets]
    arms = []
    for cadence in (1, 2, 0):
        outward = opposite_source_contrast(graph, edges, launch, cadence)
        backward = [opposite_source_contrast(graph, edges, source, cadence) for source in returns]
        for threshold in (Fraction(0), CUTOFF):
            legs = []
            echoes = []
            for v, series in zip(targets, backward, strict=True):
                arrival = first_read(outward, v, threshold)
                returned = first_read(series, home, threshold)
                # The transponder relaunches at its first qualifying read. The
                # central meter isolates this second signal by opposite signs.
                echo = arrival["layer"] + returned["layer"] if arrival and returned else None
                legs.append({"reflector_offset": addresses[v], "outward": arrival,
                             "return_from_relaunch": returned, "echo_layer": echo})
                echoes.append(echo)
            arms.append({"layers_per_field_update": cadence, "absolute_contrast_above": str(threshold),
                         "legs": legs, "differential_speed_ratio": speed_ratio(reference, echoes)})

    ideal = [arm["differential_speed_ratio"] for arm in arms if arm["absolute_contrast_above"] == "0"]
    if ideal != ["1", "1/2", None]:
        raise ValueError("Exact front, alternate-layer and parked checks failed")
    return {
        "release": receipt["release"],
        "scope": "Positive control using the v3 enrolled topology. Field evolution, signed meter, "
                 "immediate transponder and simultaneous layer clock are supplied. This receipt "
                 "does not assign a speed to a native v3 excitation.",
        "inputs_sha256": {name: receipt["inputs_sha256"][name] for name in
                          ("rows.u8", "keys.u64", "neighbors.u32", "core-mask.u8")},
        "central_offset": home_address, "reflector_offsets_near_far": list(REFLECTORS),
        "first_front_outward_paths": paths,
        "enrolled_patch_radius": PATCH_RADIUS, "vertices": len(graph), "edges": len(edges),
        "maximum_layers_observed_per_leg": WINDOW,
        "source_dipoles": [[addresses[a], addresses[b]] for a, b in (launch, *returns)],
        "reference": "Separate Boolean marker traversing one enrolled gateway per layer; "
                     "reflector relaunch is immediate.",
        "reference_echo_layers_near_far": reference, "field_arms": arms,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("material", type=Path)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    result = run(args.material)
    if args.verify:
        if result != json.loads(RESULT.read_text()):
            raise SystemExit("Replay differs from registered control")
        print("Matched both ranges, three field cadences and two detection thresholds.")
    else:
        print(json.dumps(result, indent=2))
