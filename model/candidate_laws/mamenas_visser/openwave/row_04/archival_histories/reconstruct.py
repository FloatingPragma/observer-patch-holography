"""Reconstruct independent observer histories from the two published simulation banks."""
import argparse
import hashlib
import itertools
import json
from collections import Counter
from pathlib import Path

import numpy as np
from scipy.linalg import expm
from scipy.sparse.csgraph import shortest_path


HERE = Path(__file__).resolve().parent
ARCHIVE = HERE.parent / "independent_release" / "records.json"
ARCHIVE_SHA256 = "b2f9c2411cec13e63616a4682142cbc9fb0ca5c05fb6a9ded1a8445143c892fd"
ARMS = ("native", "quarter_exchange", "sector_erasure")
STOPS = (0, 1, 11, 37, 150)
THRESHOLD = 5 / 6
SHOTS = 65_536
RADIUS = np.sqrt(np.log(2 * (2 * 60 * 5 * 3 * 13) / .005) / (2 * SHOTS))
I = np.eye(3)
TRACIAL = I / 3
UNITS = 10 ** 10


def require(condition, message):
    if not condition:
        raise ValueError(message)


def coordinate_chart(edges):
    """Reconstruct the registered labelling from distances to one oriented face."""
    adjacency = np.zeros((12, 12), dtype=bool)
    for a, b in edges:
        adjacency[a, b] = True
    native = shortest_path(adjacency, directed=False, unweighted=True)
    phi = (1 + np.sqrt(5)) / 2
    vertices = np.array([p for a in (1, -1) for b in (phi, -phi)
                         for p in ((0, a, b), (a, b, 0), (b, 0, a))])
    differences = vertices[:, None] - vertices
    graph = np.isclose(np.sum(differences ** 2, axis=2), 4)
    distances = shortest_path(graph, directed=False, unweighted=True)
    face = [0, 1, 5]
    native_addresses = [tuple(row[face]) for row in native]
    require(len(set(native_addresses)) == 12, "face signatures do not distinguish the ports")
    charts = []
    for triad in itertools.permutations(range(12), 3):
        addresses = [tuple(row[list(triad)]) for row in distances]
        if set(native_addresses) == set(addresses):
            labels = tuple(addresses.index(a) for a in native_addresses)
            if np.array_equal(distances[np.ix_(labels, labels)], native):
                charts.append(labels)
    require(len(charts) == 120, "icosahedral charts changed")
    # The historical carrier takes the lexicographically first full incidence labelling.
    return vertices[list(min(charts))]


def cross_matrix(vector):
    x, y, z = vector
    return np.array([[0, -z, y], [z, 0, -x], [-y, x, 0]])


def rotations(edges, vertices):
    generators = [cross_matrix(v) / 2 for v in vertices]
    active = []
    for a, b in edges:
        left, right = generators[a], generators[b]
        # On the first triplet W = exp[-theta(s Gamma + s² [D_a,D_b]/2)].
        log_turn = np.sqrt(2) * (left + right) / 2 + left @ right - right @ left
        active.append(expm(-np.pi / 5 * log_turn))
    return active


def source_and_meter(vertices, orientation):
    a, b = vertices[list(orientation)]
    along = a + b
    along /= np.linalg.norm(along)
    normal = np.cross(a, b)
    normal /= np.linalg.norm(normal)
    analyser = (along + np.cross(normal, along)) / np.sqrt(2)
    stock = np.repeat(TRACIAL[None, :, :], 12, axis=0)
    stock[orientation[0]] = np.outer(along, along)
    return stock, np.outer(analyser, analyser)


def overlap(left, right):
    return (1 + np.einsum("pij,pji->p", left, right)) / 2


def detector_address(plus, radius=0.):
    high = np.flatnonzero(plus - radius > THRESHOLD)
    low = np.count_nonzero(plus + radius < THRESHOLD)
    return int(high[0]) if len(high) == 1 and low == 11 else None


def read_archive_lot(lot, edges, vertices, turns):
    """Make conditional predictions and check them against the original matched-tape counts."""
    orientation = tuple(lot["unsealed_source_edge"])
    home = orientation[0]
    source, meter = source_and_meter(vertices, orientation)
    stock = {arm: source.copy() for arm in ARMS}
    frame = np.repeat(I[None, :, :], 12, axis=0)
    marker = home
    stops = {p["visits"]: p["readers"] for p in lot["panels"]}
    tape = lot["booked_orientation_and_three_signs"]
    require(tuple(stops) == STOPS and len(tape) == max(STOPS), "incomplete archive lot")
    panels, original = {}, {}
    max_residual = {arm: np.zeros(2) for arm in ARMS}
    for n in range(len(tape) + 1):
        if n in stops:
            panels[n] = (frame.copy(), {arm: s.copy() for arm, s in stock.items()})
            answers = {}
            for arm, s in stock.items():
                counts = stops[n][arm]
                means = np.asarray(counts["swap_plus"]) / SHOTS
                answers[arm] = detector_address(means, RADIUS)
                sign_error = np.max(abs(means - overlap(s, s)))
                click_error = abs(counts["fixed_frame_click"] / SHOTS - np.trace(meter @ s[home]))
                max_residual[arm] = np.maximum(max_residual[arm], [sign_error, click_error])
            answers["full_exchange"] = marker
            original[n] = answers
        if n == len(tape):
            break
        slot, signs = tape[n]
        a, b = edges[slot]
        aa, bb, ab = signs >> 2, (signs >> 1) & 1, signs & 1
        rotation = turns[slot] if aa + bb > 2 * ab else I
        frame[[a, b]] = rotation @ frame[[a, b]]
        for arm, s in stock.items():
            left, right = rotation @ s[[a, b]] @ rotation.T
            if arm == "native":
                s[[a, b]] = [left, right]
            elif arm == "quarter_exchange":
                s[[a, b]] = [.75 * left + .25 * right, .25 * left + .75 * right]
            else:
                s[[a, b]] = [TRACIAL, TRACIAL]
        if marker == a:
            marker = b
        elif marker == b:
            marker = a
    return panels, original, max_residual


def cross_history_panel(left, right):
    """Each detector frame uses only its own ordered appointments and sign word."""
    frame_a, arm_a = left
    frame_b, arm_b = right
    raw, adjusted = {}, {}
    for arm in ARMS:
        a, b = arm_a[arm], arm_b[arm]
        raw[arm] = overlap(a, b)
        a_local = frame_a.transpose(0, 2, 1) @ a @ frame_a
        b_local = frame_b.transpose(0, 2, 1) @ b @ frame_b
        adjusted[arm] = overlap(a_local, b_local)
    return {"original_meter": raw, "history_adjusted_meter": adjusted}


def classify(address, home):
    if address is None:
        return "unresolved"
    return "home" if address == home else "another_port"


def reconstruct():
    raw = ARCHIVE.read_bytes()
    require(hashlib.sha256(raw).hexdigest() == ARCHIVE_SHA256, "archived record bytes changed")
    data = json.loads(raw)
    edges = [tuple(edge) for edge in data["orientations"]]
    require(len(edges) == len(set(edges)) == 60, "incomplete menu")
    require(tuple(data["appointments"]) == STOPS, "wrong appointments")
    require(data["swaps_per_port_and_clicks_per_meter"] == SHOTS, "wrong terminal sample size")
    require([lab["seed"] for lab in data["labs"]] == [640411, 640412], "wrong source banks")
    vertices = coordinate_chart(edges)
    turns = rotations(edges, vertices)
    runs = []
    matched, flows, cross = Counter(), Counter(), Counter()
    extrema = {}
    largest_error = {arm: np.zeros(2) for arm in ARMS}
    for lab in data["labs"]:
        cases = {}
        for lot in lab["flights"]:
            orientation = tuple(lot["unsealed_source_edge"])
            panels, original, errors = read_archive_lot(lot, edges, vertices, turns)
            cases[orientation] = panels
            require(original[0]["native"] == orientation[0], "original blind launch read failed")
            for n, answers in original.items():
                for arm in ARMS:
                    matched[lab["seed"], n, arm, classify(answers[arm], orientation[0])] += 1
                flows[lab["seed"], n] += int(answers["full_exchange"] == orientation[0])
            for arm in ARMS:
                largest_error[arm] = np.maximum(largest_error[arm], errors[arm])
        require(set(cases) == set(edges) and len(lab["flights"]) == 60, "duplicate or missing lot")
        runs.append(cases)
    require(all(np.max(err) < RADIUS for err in largest_error.values()),
            "reconstruction disagrees with the archived terminal counts")
    individual = []
    for edge in edges:
        bouts = []
        for n in STOPS:
            comparison = cross_history_panel(runs[0][edge][n], runs[1][edge][n])
            native = comparison["history_adjusted_meter"]["native"]
            blank = np.delete(native, edge[0])
            require(abs(native[edge[0]] - 1) < 1e-12 and np.max(abs(blank - 2/3)) < 1e-12,
                    "adjusted native probability differs from the finite word identity")
            populations = {}
            for meter, arms in comparison.items():
                populations[meter] = {}
                for arm, plus in arms.items():
                    require(min(plus) > -1e-12 and max(plus) < 1 + 1e-12, "invalid probability")
                    answer = classify(detector_address(plus, 1e-10), edge[0])
                    cross[n, meter, arm, answer] += 1
                    key = (n, meter, arm)
                    home = plus[edge[0]]
                    lo, hi = extrema.get(key, (1, 0))
                    extrema[key] = (min(lo, home), max(hi, home))
                    populations[meter][arm] = np.rint(plus * UNITS).astype(int).tolist()
            bouts.append(populations)
        individual.append({"source_orientation": list(edge), "panels_in_appointment_order": bouts})
    summary = []
    outcomes = ("home", "another_port", "unresolved")
    for n in STOPS:
        bank = {}
        for meter in ("original_meter", "history_adjusted_meter"):
            bank[meter] = {}
            for arm in ARMS:
                lo, hi = extrema[n, meter, arm]
                bank[meter][arm] = {k: cross[n, meter, arm, k] for k in outcomes}
                bank[meter][arm]["home_probability_range"] = [round(float(lo), 10), round(float(hi), 10)]
        historical = []
        for lab in data["labs"]:
            seed = lab["seed"]
            readings = {arm: {k: matched[seed, n, arm, k] for k in outcomes} for arm in ARMS}
            readings["deterministic_full_exchange_at_home"] = flows[seed, n]
            historical.append({"seed": seed, "terminal": readings})
        summary.append({"bookings": n, "archived_matched_counts": historical, "cross_history_calculations": bank})
    return {"schema": "mamenas_visser.ow04.archival_history_frames.v1", "archive_sha256": ARCHIVE_SHA256,
            "appointments": list(STOPS), "threshold": "5/6", "historical_simultaneous_radius": round(float(RADIUS), 12),
            "largest_absolute_archived_count_residual": {
                arm: {"swap_plus": round(float(err[0]), 12), "fixed_axis": round(float(err[1]), 12)}
                for arm, err in largest_error.items()},
            "summary": summary, "calculated_probability_units": f"1/{UNITS}",
            "cross_history_conditional_plus_at_all_twelve_ports": individual}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    choice = parser.add_mutually_exclusive_group(required=True)
    choice.add_argument("--check", action="store_true", help="compare with results.json without writing")
    choice.add_argument("--output", type=Path, help="write the deterministic reconstruction to a new file")
    args = parser.parse_args()
    result = reconstruct()
    if args.check:
        require(result == json.loads((HERE / "results.json").read_text()), "archival reconstruction changed")
    else:
        with args.output.open("x", encoding="utf-8") as dest:
            # Keep each 12-port census inline in the full machine-readable record.
            header = {k: v for k, v in result.items() if k != "cross_history_conditional_plus_at_all_twelve_ports"}
            dest.write(json.dumps(header, indent=2)[:-2])
            dest.write(',\n  "cross_history_conditional_plus_at_all_twelve_ports": [\n')
            rows = result["cross_history_conditional_plus_at_all_twelve_ports"]
            dest.write(",\n".join("    " + json.dumps(row, separators=(",", ":")) for row in rows))
            dest.write("\n  ]\n}\n")
    print("Verified 120 archived releases and calculated two independent-history meters on 60 orientation pairs.")


if __name__ == "__main__":
    main()
