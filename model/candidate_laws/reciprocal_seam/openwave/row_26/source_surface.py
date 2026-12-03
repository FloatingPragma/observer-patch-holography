"""Can the reciprocal range observations surround both ends of the weighed repair?"""
import argparse
from collections import Counter
from itertools import combinations
import json
from math import log, sqrt
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

from ..row_02.regional_insertion import MATCHED, SOURCE_SEED, digest, require
from ..row_27.bundle_aperture import ranges, source_mouth, triangle
from .regional_ranging import tag_instrument
from .source_entropy import read


HERE = Path(__file__).resolve().parent
RESULT = HERE / "source-surface.json"
ENDS = (1, 3)


def closed_dimension(faces, sides):
    """Count triangle combinations with every measured edge incident an even number of times."""
    edge_bits = {edge: 1 << i for i, edge in enumerate(sides)}
    pivots = {}
    for vertices in faces:
        boundary = sum(edge_bits[edge] for edge in combinations(vertices, 2))
        while boundary:
            pivot = boundary.bit_length() - 1
            if pivot not in pivots:
                pivots[pivot] = boundary
                break
            boundary ^= pivots[pivot]
    return len(faces) - len(pivots)


def survey_ring(members, sides):
    faces = [face for face in combinations(sorted(members), 3) if triangle(face, sides) is not None]
    return faces, closed_dimension(faces, sides)


def violates_proper_sphere(face, sides, diameter):
    # In a normal ball, a shortest path of length 2R through the center
    # continues the inward tangent uniquely. A rim point therefore has at
    # most one antipode, and no rim pair can be farther than the diameter.
    lengths = [sides[edge] for edge in combinations(face, 2)]
    return max(lengths) > diameter or lengths.count(diameter) >= 2


def survey(seed, graph, rows, words, named=False):
    require(np.array_equal(words[0] & 0xfff3, words[1] & 0xfff3),
            "Source changed arrival depths or named suppliers")
    require(np.all(rows[0][list(ENDS), 1] == 0) and np.all(rows[1][list(ENDS), 1] == 1),
            "The receivers did not record the registered insertion")
    # Each arm must validate its own suppliers, including the changed source payload.
    instruments = [tag_instrument(graph, journal)[0] for journal in words]
    centers = []
    for center, partner in (ENDS, ENDS[::-1]):
        reachable = sorted(int(k) for k in np.flatnonzero(words[0][:, center] != 65535) if k != center)
        launch = {k: int(words[0][k, center]) >> 4 for k in reachable}
        # For each station, both lateral challenges start when it records the central signal.
        sides = [ranges(probe, reachable, launch) for probe in instruments]
        central = [{k: t for k in reachable if (t := probe((k,), center=center)) is not None}
                   for probe in instruments]
        require(sides[0] == sides[1] and central[0] == central[1], "Paired range records differ")
        result = {"center": center}
        for name, depth in (("first_arrival", launch), ("central_round_trip", central[0])):
            rings = []
            for r in sorted(set(depth.values())):
                members = [k for k in depth if depth[k] == r]
                faces, cycles = survey_ring(members, sides[0])
                ring = {"depth": r, "stations": len(members), "triangles": len(faces),
                        "closed_chains_dimension": cycles,
                        "partner_at_lower_depth": partner in depth and depth[partner] < r}
                if name == "central_round_trip" and faces:
                    admissible = [f for f in faces if not violates_proper_sphere(f, sides[0], r)]
                    ring["faces_passing_diameter_and_unique_antipode"] = len(admissible)
                    ring["closed_dimension_after_proper_sphere_checks"] = closed_dimension(admissible, sides[0])
                    if cycles:
                        ring["lateral_readings"] = [[i, j, sides[0][i,j]] for i,j in
                                                      combinations(sorted(members), 2) if (i,j) in sides[0]]
                        for face in faces:
                            if all(sides[0][edge] == r for edge in combinations(face, 2)):
                                remainder = [f for f in faces if f != face]
                                if closed_dimension(remainder, sides[0]) < cycles:
                                    # In Euclidean space sum |p_i - p_j|² ≤ 9R² for three
                                    # points in a radius-R ball (subtract their centroid).
                                    # For common absolute error e, sqrt(3)(R+e) >= 2R-e.
                                    half_range = r / 2
                                    minimum_error = (r - sqrt(3)*half_range) / (1+sqrt(3))
                                    ring["equilateral_diameter_face_on_a_cycle"] = {
                                        "stations": list(face), "central_half_range": half_range,
                                        "all_lateral_half_ranges": r,
                                        "euclidean_common_absolute_error_lower_bound": minimum_error}
                                    break
                if named and name == "first_arrival":
                    examples = []
                    for face in faces:
                        gates = [source_mouth(graph, words[0], k, center) for k in face]
                        if len(set(gates)) == 3:
                            lengths, area = triangle(face, sides[0])
                            examples.append({"stations": list(face), "gateway_slots": gates,
                                             "reciprocal_half_return_versions": lengths,
                                             "optical_area_in_squared_versions": float(area),
                                             "booked_in_both_arms": [k for k in face if
                                                 all(arm[k, 22] == 1 for arm in rows)]})
                    if examples:
                        ring["three_gateway_triangles"] = examples
                rings.append(ring)
            result[name] = rings
        centers.append(result)
    return {"seed": seed, "centers": centers}


def census(panels):
    counts = {}
    for name in ("first_arrival", "central_round_trip"):
        c = Counter()
        for shot in panels:
            contains_cycle = False
            for center in shot["centers"]:
                for ring in center[name]:
                    c["rings"] += 1
                    c["triangles"] += ring["triangles"]
                    c["rings_with_closed_chains"] += int(ring["closed_chains_dimension"] > 0)
                    contains_cycle |= ring["closed_chains_dimension"] > 0
                    if ring["partner_at_lower_depth"]:
                        c["rings_outside_both_depth_readings"] += 1
                        c["triangles_on_those_rings"] += ring["triangles"]
                        c["rings_with_cycle_outside_both_depth_readings"] += int(ring["closed_chains_dimension"] > 0)
                        if name == "central_round_trip":
                            c["faces_passing_proper_sphere_checks"] += ring.get("faces_passing_diameter_and_unique_antipode", 0)
                            c["rings_with_remaining_closed_chains"] += int(ring.get("closed_dimension_after_proper_sphere_checks", 0) > 0)
            c["distinct_matched_insertions_with_a_closed_chain"] += int(contains_cycle)
        counts[name] = dict(c)
    return counts


def control():
    # A regular tetrahedron has four faces and exactly one closed surface.
    stations = list(range(4))
    sides = dict.fromkeys(combinations(stations, 2), 2)
    faces, cycles = survey_ring(stations, sides)
    area = sum(triangle(face, sides)[1] for face in faces)
    scaled = dict.fromkeys(sides, 3)
    area_ratio = sum(triangle(face, scaled)[1] for face in faces) / area
    del sides[0, 1]
    remaining, open_cycles = survey_ring(stations, sides)
    antipodal = {(0, 1): 4, (0, 2): 4, (1, 2): 2}
    require(violates_proper_sphere((0, 1, 2), antipodal, 4)
            and not violates_proper_sphere((0, 1, 2), dict.fromkeys(antipodal, 2), 4),
            "Antipodal and regular triangle controls failed")
    require((len(faces), cycles, len(remaining), open_cycles) == (4, 1, 2, 0)
            and abs(area_ratio - 2.25) < 1e-12, "Surface controls failed")
    return {"complete_faces": len(faces), "complete_closed_chains_dimension": cycles,
            "faces_after_one_edge_lost": len(remaining), "closed_chains_after_loss": open_cycles,
            "area_ratio_when_edges_grow_from_two_to_three": round(area_ratio, 10)}


def entropy_path(entropy):
    """Randomize the switch on each eligible blank at one common probability t."""
    portfolio = entropy["regional_readings"]["two_station_word"]["matched_finite_portfolio"]
    blank, switched = portfolio["blank_counts"], portfolio["inserted_counts"]
    n, moved = entropy["mutually_enrolled"], entropy["eligible_switches"]
    require(sum(blank.values()) == n and
            {k: v + moved * ((k == "1,1") - (k == "0,0")) for k, v in blank.items()} == switched,
            "Switching changes additional outcomes on the entropy register")
    def slope(t):
        return moved / n * log((blank["0,0"] - t*moved) / (blank["1,1"] + t*moved))
    require(blank["1,1"] > blank["0,0"] > moved > 0, "Strict sign on the admitted path fails")
    return {"varied_parameter": "Probability of operating the registered switch on each eligible blank",
            "uniform_portfolio_size": n, "eligible_blanks": moved,
            "blank_00_and_11_counts": [blank["0,0"], blank["1,1"]],
            "entropy_slopes_at_zero_half_one_nats_per_unit_probability": [slope(t) for t in (0, 0.5, 1)],
            "mean_slope_over_full_switch": portfolio["delta_entropy_nats"],
            "relay_record_distribution": "Identical for every switch probability. The remaining seeds are "
                                         "untouched and each switched seed has identical unmarked relay dependencies.",
            "implication": "With the pair word as entropy and fixed functions of unmarked relay data as "
                           "area and volume, generalized entropy has a strictly negative derivative at every "
                           "interior probability, for every area conversion. None of these interior preparations "
                           "can saturate a differentiable fixed-volume ceiling on this admitted path."}


def measure(table):
    panels = []
    with np.load(MATCHED, allow_pickle=False) as data:
        require(int(data["seed"]) == SOURCE_SEED, "Named preparation changed")
        named = survey(SOURCE_SEED, data["neighbors"], data["rows"][0, ENDS[0]],
                       data["histories"][0, ENDS[0]], named=True)
    with TemporaryDirectory() as folder:
        entropy = read(Path(folder), table, paired_readout=lambda *args: panels.append(survey(*args)))
    require([p["seed"] for p in panels] == [p["seed"] for p in entropy["paired_switches"]],
            "Source and geometry portfolios disagree")
    # Store the exceptional panels with their raw distances so every claimed cycle
    # can be checked. The per-seed counts retain the other searches and nulls.
    per_seed = []
    for p in panels:
        closed_rings = [dict(ring, center=c["center"]) for c in p["centers"]
                        for ring in c["central_round_trip"] if ring["closed_chains_dimension"]]
        per_seed.append({"seed": p["seed"], "counts": census([p]), "closed_echo_rings": closed_rings})
    return {"law": "Reciprocal Seam v3, Level 1", "ends": list(ENDS),
            "named_archive_sha256": digest(MATCHED),
            "reference_records_sha256": entropy["release_reference_sha256"],
            "matched_insertions": len(panels), "named_shot": named,
            "portfolio": census(panels), "per_seed": per_seed, "synthetic_control": control(),
            "stationarity_of_pair_entropy_and_relay_geometry": entropy_path(entropy),
            "scope": "Reciprocal challenges use supplier-certified events and count local versions. "
                     "A nonzero closed triangle chain is necessary for a closed triangulated surface "
                     "in this survey. Enclosure of a geodesic ball, proper area and fixed proper volume "
                     "require independent geometric evidence."}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--tables", type=Path)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    report = measure(args.tables)
    if args.verify:
        require(report == json.loads(RESULT.read_text()), "Surface receipt differs from replay")
        print("Verified the source-matched surface census and tetrahedral controls.")
    else:
        RESULT.write_text(json.dumps(report, indent=2, allow_nan=False) + "\n")
        print(json.dumps(report["portfolio"], indent=2))
