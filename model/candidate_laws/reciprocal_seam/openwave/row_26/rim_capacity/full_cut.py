"""Read the stocks exposed by the six-owner boundary just after the second birth."""

import argparse
from collections import Counter
from fractions import Fraction
from itertools import product
import json
from pathlib import Path
import subprocess

from .acquire import (
    ARCHIVE, BIRTHS, GUARD, HERE, MANIFESTS, OUTSIDE, PRIVATE, SHARED,
    agreement_book, coarse_rule, enrolled_graph, load, mounted_rows,
    outside_readers, read_kernel, require,
)
from .receipt_verification import verify_receipt

# Each exposed owner has its own receiving observer on this joint placement.
JOINT = ((1597173351, 1597173350), (1597173354, 1597173355),
         (GUARD, OUTSIDE[0]), (1597173365, OUTSIDE[1]), (PRIVATE, 1597173371))
GUARDS = ((GUARD, OUTSIDE[0]), (PRIVATE, OUTSIDE[1]))


def post_birth(opening, owners, columns):
    """Distribution of sharp stocks for this opening on the registered five contacts."""
    slots = ((0,), (1, 2, 3, 4, 5), (6,))
    fine = list(product(*(slots[k] for k in opening)))
    records = {word: Fraction(1, len(fine)) for word in fine}
    for pair in SHARED:
        i, j = (owners.index(owner) for owner in pair)
        updated = Counter()
        for word, probability in records.items():
            for left, right, _, weight in columns[f"{word[i]},{word[j]}"]:
                require((load(left) != load(word[i])) == (pair in BIRTHS),
                        "Preparation changed the registered birth history")
                changed = list(word)
                changed[i], changed[j] = left, right
                updated[tuple(changed)] += probability * Fraction(weight, 4)
        records = updated
    require(sum(records.values()) == 1, "Branch weights do not sum to one")
    return records


def read_cut(archive, radius, kernel):
    row = mounted_rows(archive, radius)
    owners, accepted, _, _ = agreement_book(row, coarse_rule())
    peers = enrolled_graph(row)
    seams = sorted((o, n) for o in owners for n in peers(o).values() if n not in owners)
    require(len(seams) == 7 and all(o in peers(n).values() for o, n in seams),
            "Cut must contain all seven reciprocal crossings")
    require(set(JOINT) <= set(seams) and set(GUARDS) <= set(seams)
            and {o for o, _ in JOINT} == {o for o, _ in seams}
            and len({n for _, n in JOINT}) == len(JOINT),
            "Joint placement must cover every exposed stock with disjoint receivers")
    columns, _, wasm = outside_readers(seams)
    require(wasm == kernel["digest"], "Transport and repair use different kernels")
    detector = dict(zip(seams, columns, strict=True))

    def reading(exits, ports):
        return tuple(detector[o, n][exits[owners.index(o)]] for o, n in ports)

    results = []
    joint_labels = []
    for opening, (signs, reference_weight) in sorted(accepted.items()):
        exits = post_birth(opening, owners, kernel["columns"])
        guard_words = set()
        joint_words = Counter()
        all_ports = set()
        partitions = {}
        for stocks, probability in exits.items():
            guard = reading(stocks, GUARDS)
            joint = reading(stocks, JOINT)
            joint_labels.append([stocks[owners.index(o)] for o, _ in JOINT])
            guard_words.add(guard)
            joint_words[joint] += probability
            all_ports.add(reading(stocks, seams))
            partitions.setdefault(guard, set()).add(joint)
        # Erase both reports from the second birth, or the one exposed report
        # from the first. Either single birth coin should give two refinements.
        one_birth_counts = [
            len({reading(stocks, GUARDS + (port,)) for stocks in exits})
            for port in (JOINT[0], JOINT[1])
        ]
        d = len(guard_words)
        require(d == reference_weight and all(len(v) == 4 for v in partitions.values())
                and len(all_ports) == len(joint_words) == len(exits) == 4*d
                and all(p == Fraction(1, 4*d) for p in joint_words.values())
                and one_birth_counts == [2*d, 2*d], "Full-cut refinement failed")
        results.append(dict(opening=opening, birth_signs=signs, guard_words=d,
                            guards_and_one_birth=one_birth_counts, exposed_words=len(joint_words),
                            probability_per_exposed_word=str(Fraction(1, 4*d))))
    require(len(results) == 12 and sum(w["exposed_words"] for w in results) == 528,
            "Wrong joint count including the opening")
    joint_check = json.loads(subprocess.check_output(
        ["node", str(HERE / "exchange.mjs"), "--joint"],
        input=json.dumps(dict(seams=JOINT, labels=joint_labels)), text=True,
    ))
    require(joint_check["sha256"] == wasm and joint_check["jointRecordsCheckedInBothOrders"] == 528,
            "Five-receiver collective readout differs from individually calibrated seams")
    return dict(owners=owners, enrolled_crossings=seams, joint_placement=JOINT,
                joint_records_read_in_both_orders=joint_check["jointRecordsCheckedInBothOrders"],
                guard_placement=GUARDS, openings=results)


def measure(archive):
    kernel = read_kernel()
    near = read_cut(archive, 3000, kernel)
    far = read_cut(archive, 7904, kernel)
    require(near == far, "Nested cuts disagree")
    return dict(release="20261203-electric-seams-v1", manifests=MANIFESTS,
                wasm_sha256=kernel["digest"], **near)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path, default=ARCHIVE)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    result = measure(args.archive)
    receipt = HERE / "full-cut.json"
    if args.verify:
        verify_receipt(receipt, result, set(), 0)
        print("Verified 12 openings, 7 enrolled crossings and 528 joint records on both cuts.")
    else:
        receipt.write_text(json.dumps(result, indent=2) + "\n")
