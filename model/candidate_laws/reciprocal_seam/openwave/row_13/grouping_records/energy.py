"""Predict the held exchange/contrast mean from the grouping two observers recovered."""

from collections import Counter
from fractions import Fraction
import json
from pathlib import Path
import sys

from ....electric import swap_term
from ..tagged_composites import chamber, require
from .grouping import COLOUR_PORTS, MATCHINGS, SOURCES, TRANSFER

HERE = Path(__file__).resolve().parent


def occupations_at_split(arm, schedule, stop):
    ports = set(p + 12 for p in COLOUR_PORTS)
    weak = {23} if arm == "uud" else {16, 23}
    for a, b in schedule[:stop]:
        for occupied in (ports, weak):
            left, right = a in occupied, b in occupied
            if left != right:
                occupied ^= {a, b}
    require(len(ports) == 6 and ports.isdisjoint(weak), "Stocks lost their separate addresses")
    return sorted(ports), weak


def direct_mean(edges, ports, weak, source):
    """Every contact acts on the original six-colour signed word and a common sharp link reference."""
    stock = {}
    for word, amplitude in source.items():
        data = [0] * 36
        for p, label in zip(ports, word, strict=True):
            data[p] = label
        for p in weak:
            data[p] = 5
        stock[tuple(data)] = amplitude
    mean = Fraction(0)
    for a, b in edges:
        swap_overlap = contrast = 0
        for word, amplitude in stock.items():
            term = swap_term(word[a], word[b], 0)
            contrast += int(bool(word[a]) != bool(word[b])) * amplitude**2
            if term.flux == 0:
                out = list(word)
                out[a], out[b] = term.left, term.right
                swap_overlap += amplitude * stock.get(tuple(out), 0)
        mean += 8 * Fraction(contrast, 48) + (1 - Fraction(swap_overlap, 48)) / 2
    return mean


def report():
    grouping = json.loads((HERE / "grouping.json").read_text())
    transfer = json.loads(TRANSFER.read_text())["complete_native_transfers"]
    _, edges, _ = chamber()
    result = {}
    for arm in ("uud", "udd"):
        case = transfer[arm]
        sequence = case["tag_setup"] + case["delivery"] + case["tag_sort"]
        stop = grouping["routes"][arm]["stop_after_booked_exchanges"]
        cols, weak = occupations_at_split(arm, sequence, stop)
        occupied = set(cols) | weak
        boundary = sum((a in occupied) != (b in occupied) for a, b in edges)
        internal = sum(a in occupied and b in occupied for a, b in edges)
        weak_pairs = sum(a in weak and b in weak for a, b in edges)
        edge_set = {frozenset(e) for e in edges}
        held = [direct_mean(edges, cols, weak, source) for source in SOURCES]
        predicted = []
        for matching in MATCHINGS:
            adjacent_pairs = sum(frozenset((cols[i], cols[j])) in edge_set for i, j in matching)
            predicted.append(Fraction(17 * boundary + internal - weak_pairs + adjacent_pairs, 2))
        require(predicted == held, "Resolved pair identities did not predict the held meter")
        batches = [r for r in grouping["simulated_source_batches"] if r["arm"] == arm]
        successes = 0
        for batch in batches:
            survivors = batch["surviving_matching_indices"]
            if len(survivors) == 1:
                require(
                    predicted[survivors[0]] == held[batch["true_matching_at_reader_index"]],
                    "Decoded grouping failed the direct energy check",
                )
                successes += 1
        result[arm] = {
            "occupied_vacant_edges": boundary,
            "occupied_occupied_edges": internal,
            "adjacent_weak_pairs": weak_pairs,
            "held_contact_means_in_matching_order": list(map(str, held)),
            "counts_at_each_mean": dict(sorted(Counter(map(str, held)).items())),
            "span_in_exchange_units": str(max(held) - min(held)),
            "uniquely_decoded_batches_checked": successes,
        }
    # Move the extra lower weak stock between an attached and a separated preparation,
    # keeping the original six colours, the first lower weak stock and the same meter.
    home_cols = [12 + p for p in COLOUR_PORTS]
    home_weak = {23}
    occupied = set(home_cols) | home_weak
    neighbors = {p: {a + b - p for a, b in edges if p in (a, b)} for p in range(36)}
    separated = min(p for p in range(12) if len(neighbors[p]) == 5 and not neighbors[p] & occupied)
    attachment = []
    for source in SOURCES:
        charged = direct_mean(edges, home_cols, home_weak, source)
        neutral = direct_mean(edges, home_cols, home_weak | {16}, source)
        split = direct_mean(edges, home_cols, home_weak | {separated}, source)
        require(split - charged == Fraction(85, 2), "Detached lower-stock calibration differs")
        attachment.append(split - neutral)
    require(len(set(attachment)) == 1, "Attachment reading depends on a hidden pairing")
    result["equal_inventory_home_comparison"] = {
        "home_extra_weak_port": 4,
        "isolated_weak_observer": chamber()[0][0],
        "isolated_weak_port": separated,
        "extra_weak_cost_at_separated_port": "85/2",
        "attached_minus_charged_contact_mean": str(Fraction(85, 2) - attachment[0]),
        "separated_minus_attached_contact_mean": str(attachment[0]),
        "fixed_hidden_matchings_checked": len(attachment),
        "attached_port_neighbors_global": sorted(neighbors[16]),
        "isolated_port_neighbors_global": sorted(neighbors[separated]),
    }
    return result


if __name__ == "__main__":
    output = json.dumps(report(), indent=2) + "\n"
    if "--verify" in sys.argv:
        require(output == (HERE / "energy.json").read_text(), "Energy receipt changed")
        print("Grouping predictions match the held energy meter on both sets of fifteen preparations.")
    else:
        print(output, end="")
