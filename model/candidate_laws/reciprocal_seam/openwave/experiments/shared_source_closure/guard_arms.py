"""Construct the two minimal mixtures for the measured six-owner source contrast."""

from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, product

from ....electric import CHARGE_THIRDS
from ...row_26.four_routes.guards import census, coarse_rule, load
from ...row_26.guard_reconstruction import sphere_transfer as sphere
from ...row_26.guard_reconstruction.work import REFINEMENTS
from ..modular_shell_response.guards import electric_trace


def retained_entropy(owners, reference, arms, guards, chart):
    """Exponentiate 132 times each Shannon first variation to retain exact arithmetic."""

    def ratio(key):
        counts = Counter(key(w, s) for w, s in reference)
        delta = Counter(key(w, s) for w, s in arms[1])
        delta.subtract(key(w, s) for w, s in arms[-1])
        result = Q(1)
        for record, shift in delta.items():
            result *= Q(counts[record]) ** (-shift)
        return result

    def loads(word, group):
        return tuple(load(word[i]) for i in group)

    results = {}
    for size in range(len(owners) + 1):
        for group in combinations(range(len(owners)), size):
            results[group] = ratio(lambda word, sign: loads(word, group))
    positive = [set(g) for g, v in results.items() if v > 1]
    largest = [g for g in positive if not any(g < h for h in positive)]
    # Give the chart every possible named centre and radius. A station at the
    # same distance as another one enters with it. Outside owners are retained.
    sites = {int(a): pos for a, pos in chart["positions"].items()}
    balls = []
    tested = 0
    for home, centre in sorted(sites.items()):
        distance = {
            a: sum((x - y) ** 2 for x, y in zip(centre, pos, strict=True))
            for a, pos in sites.items()
        }
        levels = sorted(set(distance.values()))
        for i, radius_sq in enumerate(levels):
            members = {a for a, d in distance.items() if d <= radius_sq}
            subset = tuple(j for j, a in enumerate(owners) if a in members)
            tested += 1
            if results[subset] > 1:
                balls.append(
                    dict(
                        home=home,
                        last_included_squared=radius_sq,
                        first_excluded_squared=levels[i + 1]
                        if i + 1 < len(levels)
                        else None,
                        sources=[owners[j] for j in subset],
                        extra_stations=sorted(members - set(owners)),
                    )
                )
    ordered = sorted(
        balls,
        key=lambda b: (len(b["extra_stations"]), b["last_included_squared"], b["home"]),
    )
    return {
        "exponential": "exp(132 times the entropy derivative in nats)",
        "all_coarse_observer_subsets": len(results),
        "subset_ratio_counts": dict(
            sorted(Counter(map(str, results.values())).items())
        ),
        "maximal_positive_load_menus": [
            [owners[i] for i in sorted(g)] for g in largest
        ],
        "both_guard_loads": str(results[tuple(sorted(guards))]),
        "both_guard_loads_and_birth_signs": str(
            ratio(lambda w, s: (loads(w, guards), s))
        ),
        "all_six_loads": str(results[tuple(range(len(owners)))]),
        "full_sharp_opening": str(ratio(lambda w, s: w)),
        "supplied_chart_apertures": tested,
        "positive_source_marginal_in_chart_apertures": len(balls),
        "positive_apertures_with_no_extra_station": sum(
            not b["extra_stations"] for b in balls
        ),
        "smallest_radius_after_minimizing_extra_stations": ordered[0]
        if ordered
        else None,
    }


def read(source, survey):
    schedule = sphere.booking(sphere.TARGET)
    book, accepted = census(schedule, [schedule[2], schedule[4]], coarse_rule())
    owners = book["owners"]
    if survey["manifests"] != source["manifests"] or survey["owners"] != owners:
        raise ValueError("Chart and six-source panel differ")
    guards = [owners.index(i) for i in source["guard_owners"]]
    slots = [(owners.index(i), owners.index(j)) for i, j in schedule]
    arms = {1: [], -1: []}
    reference = []
    for coarse, (birth_signs, multiplicity) in accepted.items():
        words = list(product(*(REFINEMENTS[i] for i in coarse)))
        if len(words) != multiplicity:
            raise ValueError("Uncounted fine opening")
        reference.extend((word, birth_signs) for word in words)
        for sign, levels in enumerate(((0, 4), (6, 5))):
            if birth_signs != (sign, sign):
                continue
            for word in words:
                left, right = (word[i] for i in guards)
                if left in levels and right in levels:
                    arms[1 if left != right else -1].append((word, birth_signs))

    def records(arm):
        histories = Counter()
        singles = Counter()
        clicks = 0
        for word, sign in arm:
            clicks += (load(word[guards[0]]) + load(word[guards[1]])) % 2
            singles.update(enumerate(word))
            for history, p in electric_trace(word, slots, slots[0]):
                key = (sign, tuple(CHARGE_THIRDS[i] for i in word), history)
                histories[key] += p / len(arm)
        return singles, histories, Q(clicks, len(arm))

    positive, negative = arms.values()
    if len(positive) != 4 or len(negative) != 4:
        raise ValueError("The signed difference no longer has four atoms on each side")
    up, down = records(positive), records(negative)
    if up[:2] != down[:2] or sum(up[1].values()) != 1 or (up[2], down[2]) != (1, 0):
        raise ValueError(
            "Arm marginals, complete electric histories or joint readout differ"
        )
    recovered = Counter()
    for weight, arm in arms.items():
        for word, _ in arm:
            recovered[tuple(load(word[i]) for i in guards)] += weight
    rows = zip(source["positive_counts"], source["reference_counts"], strict=True)
    for i, (changed, baseline) in enumerate(rows):
        if any(changed[j] - baseline[j] != recovered[i, j] for j in range(3)):
            raise ValueError("The arm preparation differs from the measured source")
    support = book["both_birth_weight"]
    gain = Q(support, len(positive))
    delta_s = Q(source["charge_in_units_log2"])
    return {
        "owners": owners,
        "all_openings": book["total"],
        "both_formed": support,
        "order": "signed arms have four equally weighted sharp openings each",
        "off_diagonal": [list(w) for w, _ in positive],
        "diagonal": [list(w) for w, _ in negative],
        "electric_history_classes_per_arm": len(up[1]),
        "joint_odd_probabilities": [str(up[2]), str(down[2])],
        "arm_contrast_over_source_derivative": str(gain),
        "required_eta_times_rim_difference_in_log_two_at_zero_error": str(
            -gain * delta_s
        ),
        "joined_exchange_contrast_between_arms": str(
            gain * Q(source["joined_contact"]["held_energy_difference"])
        ),
        "retained_record_audit": retained_entropy(
            owners, reference, arms, guards, survey["causal_survey"]
        ),
    }
