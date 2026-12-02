"""Test two fixed range assignments against a longer authenticated observer history."""

import argparse
from collections import Counter
import gzip
from hashlib import sha256
from itertools import combinations
import json
from math import sqrt
from pathlib import Path


HERE = Path(__file__).resolve().parent
ORDER = HERE.parent / "observer_tests/causality"


def measure():
    geometry = json.loads((ORDER / "order-geometry.json").read_text())
    raw = gzip.decompress((ORDER / "observer-past-order.json.gz").read_bytes())
    if sha256(raw).hexdigest() != geometry["source_order_uncompressed_sha256"]:
        raise ValueError("Geometry and authenticated history differ")
    journal = json.loads(raw)
    events = [tuple(e) for e in journal["events_owner_offset_and_version"]]
    parents = [[] for _ in events]
    for i, j in journal["covers_earlier_later_indices"]:
        if not i < j or events[j][1] != events[i][1]+1:
            raise ValueError("Incorrect supplying version")
        parents[j].append(i)
    ancestors = []
    for i, incoming in enumerate(parents):
        mask = 1 << i
        for j in incoming:
            mask |= ancestors[j]
        ancestors.append(mask)

    # The small interval supplies the coordinates. The proposed extension
    # keeps each owner stationary and assigns t=100*version to later events.
    training = set(map(tuple, geometry["events_in_coordinate_order"]))
    xy = {}
    for (a, v), (t, x, y) in zip(geometry["events_in_coordinate_order"],
                                geometry["flat_two_space_one_time_coordinates_t_x_y"]):
        if t != 100*v or xy.setdefault(a, (x, y)) != (x, y):
            raise ValueError("The base chart changed")
    centre = journal["center_offset"]
    target = geometry["nonplanar_order_witness"]["owner_given_nonzero_z"]
    home_panel = {a for a, v in training if v == 1}
    chosen = [i for i, (owner, _) in enumerate(events) if owner in xy]
    pairs = list(combinations(chosen, 2))

    def slack(i, j, shift=None):
        (a, t), (b, u) = events[i], events[j]
        xa, ya = xy[a]
        xb, yb = xy[b]
        if shift:
            owner, delta_x = shift
            xa += delta_x * (a == owner)
            xb += delta_x * (b == owner)
        return (100*(t-u))**2 - (xa-xb)**2 - (ya-yb)**2

    def crosses_target(i, j):
        return (events[i][0] == target) != (events[j][0] == target)

    # Select the fifth station using only which forecast changes when
    # the target is lifted by 40. Reachability outcomes are still withheld.
    sensitive = [(i, j) for i, j in pairs if crosses_target(i, j)
                 and not (events[i] in training and events[j] in training)
                 and 0 <= slack(i, j) < 1600]
    partners = {events[k][0] for pair in sensitive for k in pair} - {target}
    if len(partners) != 1:
        raise ValueError("Different geometry-sensitive landmarks")
    fifth, = partners
    five = home_panel | {fifth}
    # Report the measured ordinal lags without using a chart, spatial position
    # or an identification of a journal version with physical elapsed time.
    lags = []
    for source, receiver in ((target, fifth), (fifth, target), (target, centre), (centre, target)):
        first_seen = Counter()
        censored = 0
        receiver_events = [(j, v) for j, (owner, v) in enumerate(events) if owner == receiver]
        for i, (owner, version) in enumerate(events):
            if owner != source:
                continue
            receiver_versions = [later for j, later in receiver_events if ancestors[j] & (1 << i)]
            if receiver_versions:
                first_seen[min(receiver_versions) - version] += 1
            else:
                censored += 1
        lags.append({"source": source, "receiver": receiver,
                     "first_recorded_contribution_by_version_lag": {str(k): n for k, n in sorted(first_seen.items())},
                     "source_events_without_receipt_before_tip": censored})
    panels = {name: {"pairs": 0, "planar_75_matches": 0, "raised_85_matches": 0}
              for name in ("training", "four_held", "five_held", "nine_held", "target_pairs_held")}
    fixed_failures = 0
    shifted = {"training_matches": 0, "five_held_matches": 0}
    bounds = {"five": [0, None], "all_target_comparisons": [0, None]}
    for i, j in pairs:
        owners = {events[i][0], events[j][0]}
        comparison = bool(ancestors[j] & (1 << i))
        initial = events[i] in training and events[j] in training
        incident = crosses_target(i, j)
        remaining = slack(i, j)
        planar = remaining >= 0
        raised = remaining >= 1600 * incident
        names = ["training"] if initial else ["nine_held"]
        if not initial:
            if owners <= five:
                names.append("five_held")
            if owners <= home_panel:
                names.append("four_held")
            if target in owners:
                names.append("target_pairs_held")
            if target not in owners and raised != comparison:
                fixed_failures += 1
        for name in names:
            p = panels[name]
            p["pairs"] += 1
            p["planar_75_matches"] += int(planar == comparison)
            p["raised_85_matches"] += int(raised == comparison)
        if initial or owners <= five:
            alt_match = (slack(i, j, (fifth, -4)) >= 0) == comparison
            shifted["training_matches" if initial else "five_held_matches"] += int(alt_match)
        if incident:
            for name, bound in bounds.items():
                if name == "five" and not owners <= five:
                    continue
                if comparison:
                    bound[1] = remaining if bound[1] is None else min(remaining, bound[1])
                else:
                    bound[0] = max(remaining, bound[0])

    def observed(first, second):
        i, j = events.index(tuple(first)), events.index(tuple(second))
        return bool(ancestors[j] & (1 << i))

    repeated = [
        {"earlier": [1597151117, 0], "later": [1597151115, 2]},
        {"earlier": [1597151117, 2], "later": [1597151115, 4]},
    ]
    for example in repeated:
        example["later_reads_from_earlier_transitively"] = observed(example["earlier"], example["later"])
    if [e["later_reads_from_earlier_transitively"] for e in repeated] != [True, False]:
        raise ValueError("Missing time-translation counterexample")
    if len(sensitive) == 0 or any(ancestors[j] & (1 << i) for i, j in sensitive):
        raise ValueError("Different range-sensitive order comparison")
    if ([panels[k]["raised_85_matches"] for k in ("training", "five_held", "target_pairs_held")]
            != [panels[k]["pairs"] for k in ("training", "five_held", "target_pairs_held")]):
        raise ValueError("Changed local order agreement")
    return {
        "source_order_uncompressed_sha256": geometry["source_order_uncompressed_sha256"],
        "central_tip_version": journal["tip_version"], "central_offset": centre,
        "target_offset": target, "fifth_offset": fifth, "anchor_offsets": sorted(home_panel),
        "selection": "Compare all positioned owners whose events occur in the archived past of central version 16. A held pair has at least one event outside the original 19-event interval. The fifth station is the sole owner whose comparisons with the target switch predicted order in the two registered charts. Multiple pairs on the same stationary histories test one threshold.",
        "fixed_positions": {str(k): list(xy[k]) for k in sorted(xy)},
        "fifth_target_squared_planar_separation": sum((a-b)**2 for a,b in zip(xy[target], xy[fifth])),
        "sensitive_version_gaps": sorted({abs(events[i][1]-events[j][1]) for i,j in sensitive}),
        "sensitive_pairs_all_incomparable": len(sensitive),
        "first_contributions_in_reported_past": lags,
        "panels": panels,
        "conditional_depth_squared_bounds_lower_exclusive_upper_inclusive": bounds,
        "five_panel_range_lower_exclusive_in_original_chart_units": sqrt(75**2+bounds["five"][0]),
        "nine_panel_common_held_errors_touching_only_unmoved_owners": fixed_failures,
        "planar_75_with_fifth_shifted_to_x_minus_74": shifted,
        "same_station_pair_and_signed_version_lag_with_opposite_order": repeated,
        "scope": "Order is transitive read-from dependence in the complete finite past, including paths through other owners. Version is a journal ordinal. The numerical bounds assume the static supplied positions, common rates, t=100*version and unit cone speed. The shifted fifth is an alternate fit. The repeated station-pair example defeats every stationary flat placement with a common constant version rate, even with constant per-station offsets. These data do not give a physical length or a light travel time.",
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    result = measure()
    if args.verify:
        if result != json.loads((HERE / "range-order.json").read_text()):
            raise ValueError("Range comparison differs from the registered result")
    else:
        print(json.dumps(result, indent=2))
