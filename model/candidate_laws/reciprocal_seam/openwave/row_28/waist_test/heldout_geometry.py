"""Predict withheld tours from observer 0's clocked near-shell tag returns."""

import argparse
from collections import defaultdict
from itertools import combinations, product
import json
from math import atan2, dist, pi, remainder, sqrt, tau
from pathlib import Path

import numpy as np
from scipy.stats import binomtest

from ..clocked_waist_ambiguity import STOP, closed_paths, inventory, relay, transcript_digest
from ...row_30.cross_level import RUNS, central_reads, enrolled_graph, level202_rows, require
from ....clocks.audit import GAP, UNIT


HERE = Path(__file__).resolve().parent


def phase_intervals(panel):
    """Joint 99% binomial intervals for the unwrapped material hand phases."""
    counts = panel["click_counts_by_version"]
    copies = panel["preparations_per_axis"]
    coverage = 1 - 0.01 / (2 * len(counts))
    angles = []
    for cosine, sine in counts:
        box = []
        for hits in (cosine, sine):
            ci = binomtest(hits, copies).proportion_ci(coverage, method="exact")
            box.append([ci.low - 1/6, ci.high - 1/6])
        require(any(lo > 0 or hi < 0 for lo, hi in box), "The quadrature box contains zero")
        raw = atan2(sine / copies - 1/6, cosine / copies - 1/6)
        center = raw if not angles else angles[-1][1] + remainder(raw - angles[-1][1], tau)
        corners = [center + remainder(atan2(y, x) - raw, tau) for x, y in product(*box)]
        lo, hi = min(corners), max(corners)
        if angles:
            require(lo > angles[-1][2] and hi - angles[-1][0] < pi, "Unresolved phase branch")
        angles.append((lo, center, hi))
    return angles


def clock_intervals(panel):
    """Durations from the reference reading, in pulses."""
    angles = phase_intervals(panel)
    lo0, center0, hi0 = angles[0]
    step = GAP * UNIT
    return [(0.0, 0.0, 0.0)] + [((lo - hi0)/step, (center - center0)/step, (hi - lo0)/step)
                                  for lo, center, hi in angles[1:]]


def euclidean_upper(radial, anchor_a, anchor_b):
    """Conservative bound for the missing three-leg return in any Euclidean dimension."""
    # Direct return is twice radius. Each training tour pays both radial legs,
    # so its transverse length is at least the lower tour bound minus the
    # largest possible sum of its two radii.
    diameter = radial[2]
    a, b = [max(0.0, tour[0] - diameter) for tour in (anchor_a, anchor_b)]
    if max(a, b) > diameter + 1e-12:
        return None
    # For three position vectors, the sum of squared pair separations equals
    # 3 times the sum of squared radii minus the squared norm of their sum.
    scatter = 9 * (diameter / 2)**2 - a*a - b*b
    if scatter < -1e-12:
        return None
    # ||x_j-x_k|| <= ||x_j+x_i|| + ||x_k+x_i|| by the triangle inequality;
    # the parallelogram identity bounds both terms from the two training legs.
    antipode = sqrt(max(0.0, diameter**2 - a*a)) + sqrt(max(0.0, diameter**2 - b*b))
    return diameter + min(diameter, sqrt(max(0.0, scatter)), antipode)


def evaluate(radial, tours):
    """Keep the lower-address-first training direction fixed throughout."""
    reverse_misses = []
    triangle_misses = []
    pairs = sorted(tours)
    stations = sorted({x for pair in pairs for x in pair})
    for i, j in pairs:
        forward, reverse = tours[i, j]
        if forward[2] < reverse[0] or reverse[2] < forward[0]:
            reverse_misses.append({
                "station_offsets": [i, j],
                "predicted_from_forward_pulses": [round(v, 5) for v in forward],
                "withheld_reverse_pulses": [round(v, 5) for v in reverse],
            })
    tested = training_excluded = 0
    for triple in combinations(stations, 3):
        for anchor in triple:
            j, k = sorted(x for x in triple if x != anchor)
            train = [tours[tuple(sorted((anchor, x)))][0] for x in (j, k)]
            upper = euclidean_upper(radial, *train)
            if upper is None:
                training_excluded += 1
                continue
            tested += 1
            target = tours[j, k][0]
            if target[0] > upper + 1e-12:
                triangle_misses.append({
                    "training_anchor_offset": anchor, "withheld_pair_offsets": [j, k],
                    "training_tour_pulses": [round(t[1], 5) for t in train],
                    "predicted_upper_pulses": round(upper, 5),
                    "withheld_tour_pulses": [round(v, 5) for v in target],
                })
    return {
        "station_count": len(stations), "held_reverse_count": len(pairs),
        "held_reverse_misses": reverse_misses, "held_triangle_count": tested,
        "training_already_excludes_flat_geometry": training_excluded,
        "held_flat_triangle_misses": triangle_misses,
    }


def control():
    """Known proper ranges in a stationary locally Euclidean, prompt apparatus."""
    stations = [(1, 0, 0), (-1, 0, 0), (0, 1, 0), (0, 0, 1)]
    tours = {}
    for i, j in combinations(range(len(stations)), 2):
        time = 2 + dist(stations[i], stations[j])
        tours[i, j] = ((time,)*3, (time,)*3)
    result = evaluate((2.0,)*3, tours)
    require(result["held_triangle_count"] == 12 and not result["held_flat_triangle_misses"]
            and not result["held_reverse_misses"], "Known Euclidean control failed")
    return result


def audit(material):
    folder = RUNS / "level202-r3000"
    journal = json.loads((folder / "level202-central.json").read_text())
    home = int(journal["observer_native_address"]) - int(journal["key_offset_base"])
    archived = central_reads(folder / journal["journal"], journal, max_version=STOP)
    reader = level202_rows(material, journal)

    def row(owner):
        return reader(np.uint64(owner))

    neighbors = enrolled_graph(row)
    readings, successors, events, _ = relay(home, inventory(home, neighbors), row, neighbors, lambda i, j: 0)
    require(readings == archived, "The central first receipts differ from the archive")
    direct, pairs = closed_paths(home, successors)
    digest = transcript_digest(readings, direct, pairs)
    original = json.loads((HERE.parent / "beacon_area/results.json").read_text())
    require(digest == original["matched_echo_transcript_sha256"], "Different tag experiment")
    run = json.loads((HERE / "results.json").read_text())["level202_certified_window"]
    require(run["center"] == journal["observer_native_address"]
            and run["input_digest"] == journal["journal_file_sha256"]
            and run["last_tested_version"] == STOP, "Clock and tag runs do not match")
    ticks = clock_intervals(run["added_local_clock_readout"])
    routes = defaultdict(dict)
    direct = dict(direct)
    for shell, i, j, forward, reverse in pairs:
        require(direct[i] == direct[j] == shell, "Different direct ranges")
        require(forward is not None and reverse is not None, "Censored transverse reading")
        routes[shell][i, j] = (ticks[forward], ticks[reverse])
    return {
        "schema": "reciprocal-seam-v3.heldout-tag-geometry.v1",
        "observer_offset": home, "central_window": STOP, "central_first_receipts": len(archived),
        "ancestral_events": events, "journal_sha256": journal["journal_file_sha256"],
        "tag_transcript_sha256": digest,
        "clock_pulses_by_return_version_lower_estimate_upper_99_joint": [
            [round(x, 5) for x in t] for t in ticks],
        "assumptions": "Stationary reflectors, prompt reciprocal signal legs, no additional waiting, and central hand measuring proper duration. The triangle test also assumes locally Euclidean optical distances throughout the tested configurations.",
        "folds": "All reflector pairs on the registered 2-, 4- and 8-pulse cohorts. Train on lower-address-first tours. Withhold their reverse for reciprocity. For each triple and each anchor, withhold both directions of the opposite edge and test its lower-address-first reading. Folds reuse recorded hand phases and are dependent.",
        "level202_by_direct_return_version": {
            shell: evaluate(ticks[shell], table) for shell, table in sorted(routes.items())},
        "known_euclidean_control": control(),
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("material", type=Path)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    output = json.dumps(audit(args.material), indent=2) + "\n"
    if args.verify:
        require(output == (HERE / "heldout-geometry.json").read_text(), "Held-out receipt differs")
    else:
        print(output, end="")
