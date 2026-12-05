"""Exact stationary chart comparisons on seven owners of the Level 1 order."""

import argparse
from fractions import Fraction
from itertools import combinations
import json
from pathlib import Path

from ...access.causal_growth import (
    ARCHIVE, RELEASE, all_consultations, compare_with_literal_kernel, credited_parents,
    read_registered, require,
)


HERE = Path(__file__).resolve().parent
UNIT = 100
CALIBRATION_TIP = 5
OWNERS = (0, 1, 3, 4, 7, 8, 16)
# Two placements chosen to satisfy the credited relations through observer 0
# version five. The assignments are held fixed in the subsequent audit.
PLANAR = {
    0: (0, 0, 0), 1: (170, -85, 0), 3: (86, -45, 0), 4: (0, 96, 0),
    7: (54, 176, 0), 8: (-54, 176, 0), 16: (-86, -45, 0),
}
RANK_THREE = {
    0: (0, 0, 0), 1: (180, 0, 0), 3: (90, 0, 0), 4: (-45, 78, 0),
    7: (-84, 145, 60), 8: (-84, 145, -60), 16: (-45, -78, 0),
}
# Fit after the freeze test. It is a counterexample to excluding dimension
# two for these seven owners, not a success on independent data.
PLANAR_REFIT = {
    0: (0, 0, 0), 1: (171, -96, 0), 3: (87, -46, 0), 4: (3, 98, 0),
    7: (46, 185, 0), 8: (-55, 176, 0), 16: (-86, -45, 0),
}


def event_key(e):
    return e[1], e[0]


def transitive_ancestors(parents):
    ancestors = {}
    for e in sorted(parents, key=event_key):
        require(all(x in ancestors for x in parents[e]), "Missing prior snapshot")
        ancestors[e] = {e} | set().union(*(ancestors[x] for x in parents[e]))
    return ancestors


def credited_history(archive):
    ports, loads, words, manifest_sha, journal_sha = read_registered(archive, 1)
    last, parents = credited_parents(ports, loads, words)
    compare_with_literal_kernel(ports, loads, words, parents, last)
    ancestors = transitive_ancestors(parents)
    return ports, last, ancestors, manifest_sha, journal_sha


def interval(ancestors, owner, tip, *, subset=None):
    return {
        e for e in ancestors[(owner, tip)] if (owner, 0) in ancestors[e]
        and (subset is None or e[0] in subset)
    }


def range_squared(positions, a, b):
    return sum((x - y)**2 for x, y in zip(positions[a], positions[b], strict=True))


def compare(events, positions, ancestors, *, known=frozenset()):
    checked = matched = timelike = 0
    first_failure = None
    sign_margin = None
    for a, b in combinations(sorted(events, key=event_key), 2):
        if a in known and b in known:
            continue
        dt = UNIT * (b[1] - a[1])
        square = dt ** 2 - range_squared(positions, a[0], b[0])
        actual = a in ancestors[b]
        expected = dt > 0 and square > 0
        agrees = square != 0 and actual == expected
        matched += int(agrees)
        timelike += int(actual)
        checked += 1
        sign_margin = abs(square) if sign_margin is None else min(sign_margin, abs(square))
        if not agrees and first_failure is None:
            first_failure = {
                "possible_earlier_event": a, "possible_later_event": b,
                "witnessed_ancestorship": actual, "chart_strict_future": expected,
                "minkowski_squared_interval_chart_units": square,
            }
    return {
        "events": len(events), "checked_pairs": checked,
        "matched_pairs": matched, "witnessed_comparable_pairs": timelike,
        "minimum_absolute_squared_interval_chart_units": sign_margin,
        "first_disagreement": first_failure,
    }


def determinant(rows):
    (a, b, c), (d, e, f), (g, h, i) = rows
    return a*(e*i-f*h) - b*(d*i-f*g) + c*(d*h-e*g)


def analyze(archive):
    ports, last, anc, manifest_sha, journal_sha = credited_history(archive)
    base = interval(anc, 0, CALIBRATION_TIP)
    require(tuple(sorted({a for a, _ in base})) == OWNERS and len(base) == 21,
            "Registered calibration scope changed")
    require(last[0] == 11 and last[3] == 11 and dict(ports[0])[1] == 3,
            "Registered held receivers or endpoint histories changed")
    central = interval(anc, 0, last[0], subset=OWNERS)
    neighbor = interval(anc, 3, last[3], subset=OWNERS)
    neighbor_four = interval(anc, 4, last[4], subset=OWNERS)
    other = interval(anc, 16, 5, subset=OWNERS)
    require(central >= base and len(central) == 54, "Changed central holdout aperture")

    def scores(positions):
        calibration = compare(base, positions, anc)
        require(calibration["first_disagreement"] is None, "Changed starting witness")
        planar_rank = determinant([positions[j] for j in (3, 4, 7)])
        return {
            "station_positions": positions,
            "calibration_central_tick_5": calibration,
            "central_pairs_excluding_calibration_by_later_tip": {
                tick: compare(interval(anc, 0, tick, subset=OWNERS), positions, anc, known=base)
                for tick in range(CALIBRATION_TIP+1, last[0]+1)
            },
            "neighbor_3_tick_11_excluding_calibration": compare(neighbor, positions, anc, known=base),
            "neighbor_4_tick_11_excluding_calibration": compare(neighbor_four, positions, anc, known=base),
            "neighbor_16_tick_5_excluding_calibration": compare(other, positions, anc, known=base),
            "squared_range_0_to_4_in_ctP_squared": str(Fraction(range_squared(positions, 0, 4), UNIT**2)),
            "squared_range_7_to_8_in_ctP_squared": str(Fraction(range_squared(positions, 7, 8), UNIT**2)),
            "oriented_determinant_of_rays_from_0_to_3_4_7_chart_units": planar_rank,
            "station_tetrahedron_0_3_4_7_volume_in_ctP_cubed": str(Fraction(abs(planar_rank), 6*UNIT**3)),
        }

    planar, rank_three, refit = map(scores, (PLANAR, RANK_THREE, PLANAR_REFIT))
    require(rank_three["central_pairs_excluding_calibration_by_later_tip"][11]["matched_pairs"] == 1221
            and refit["central_pairs_excluding_calibration_by_later_tip"][11]["matched_pairs"] == 1221,
            "Changed complete central comparison")
    require(rank_three["neighbor_3_tick_11_excluding_calibration"]["first_disagreement"] is None
            and rank_three["neighbor_16_tick_5_excluding_calibration"]["first_disagreement"] is not None,
            "Registered overlap success/failure changed")
    require(planar["central_pairs_excluding_calibration_by_later_tip"][6]["first_disagreement"] is None
            and planar["central_pairs_excluding_calibration_by_later_tip"][7]["first_disagreement"] is not None,
            "Changed first planar witness failure")
    wide = transitive_ancestors(all_consultations(ports, last))
    wider_control = {
        "scope": "Compare all possible enrolled consultations on the same credited event selection; this is not a measurement that all communications causally affected a later record.",
        "neighbor_4_tick_11": compare(neighbor_four, RANK_THREE, wide, known=base),
        "neighbor_16_tick_5": compare(other, RANK_THREE, wide, known=base),
    }
    require(all(wider_control[k]["first_disagreement"] is None
                for k in ("neighbor_4_tick_11", "neighbor_16_tick_5")),
            "Changed all-consultations control")
    return {
        "release": RELEASE, "level": 1, "manifest_sha256": manifest_sha,
        "journal_sha256": journal_sha, "archived_events_reproduced": len(anc),
        "scope": "Flat stationary candidate charts for a restricted witnessed order. Only observer 0's clock unit is given; placing all clocks at rest with equal rates and chart time 100*local_version is a model choice, not a synchronized reading.",
        "chart_units_per_Planck_time_or_Planck_time_times_c": UNIT,
        "named_station_subset": OWNERS, "calibration_events": sorted(base, key=event_key),
        "central_last_tip_full_interval_events": len(interval(anc, 0, last[0])),
        "central_last_tip_restricted_interval_events": len(central),
        "shared_event_count_central_last_and_neighbor_3_last": len(central & neighbor),
        "shared_event_count_central_last_and_neighbor_16_tick_5": len(central & other),
        "frozen_planar": planar, "frozen_rank_three": rank_three, "post_holdout_planar_refit": refit,
        "frozen_rank_three_all_consultations_on_same_events": wider_control,
    }


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--archive", type=Path, default=ARCHIVE)
    p.add_argument("--verify", action="store_true")
    a = p.parse_args()
    out = json.dumps(analyze(a.archive), indent=2) + "\n"
    if a.verify:
        require(out == (HERE/"placement.json").read_text(), "Changed geometry replay")
        print("Verified both Level 1 stationary geometry candidates and their limits")
    else:
        print(out, end="")


if __name__ == "__main__":
    main()
