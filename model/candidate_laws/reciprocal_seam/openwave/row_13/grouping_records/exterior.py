"""Exact two- and three-owner exterior herald, trace scan and same-seam phase control."""

from collections import Counter
from fractions import Fraction
from hashlib import sha256
from itertools import combinations, product
import json
from math import factorial
from pathlib import Path
import sys

import numpy as np

from ....electric import CHARGE_THIRDS, swap_term
from ....engine import native_inputs
from ...row_12.forced_response.forced_response import WEAK_SINGLE, directions
from ..tagged_composites import require

HERE = Path(__file__).resolve().parent
RUNS = HERE.parents[2] / "runs"
LEVEL1_MANIFEST = "af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3"


def selected_path():
    manifest = RUNS / "manifest.json"
    archive = RUNS / "level1-seed2026120113.npz"
    m, a = [sha256(path.read_bytes()).hexdigest() for path in (manifest, archive)]
    require(
        m == "dd98ef3fee08a642666aa16e93f2113458f986dc3bd88e3c99f010314e80107a"
        and a == "7d8e08e1537ba838aebe0c90dc107acd0b1048e784758bcff4c1a42f4b3c0a1e",
        "Level 1 release changed",
    )
    if "--manifest" in sys.argv:
        path = Path(sys.argv[sys.argv.index("--manifest") + 1])
        raw = path.read_bytes()
        require(
            sha256(raw).hexdigest() == LEVEL1_MANIFEST
            and json.loads(raw)["files"]["level1/" + archive.name]["sha256"] == a,
            "Mounted release manifest does not authenticate this archive",
        )
    with np.load(archive, allow_pickle=False) as data:
        rows = data["primary_rows"]
        peers, _ = native_inputs(data["neighbors"], data["reverse"], rows)
    singles = {
        i
        for i, row in enumerate(rows)
        if tuple(row[:4]) == (1, 1, 1, 255) and all((slot >> 4) in (0, 3) for slot in row[4:7])
    }
    paths = [
        (a, b, c) for b in singles for a, c in combinations(sorted(j for _, j in peers[b] if j in singles), 2)
    ]
    path = min(paths)
    return {
        "level1_release_manifest_sha256": LEVEL1_MANIFEST,
        "rer_runs_index_sha256": m,
        "archive_sha256": a,
        "observer_path": path,
        "eligible_paths": len(paths),
        "archived_home_prefixes": [list(map(int, rows[i, :7])) for i in path],
    }


def exchange(state, edge):
    word, flux = map(list, state)
    term = swap_term(word[edge], word[edge + 1], flux[edge])
    require(term.amplitude == 1 and term.collar is None, "Booked exchange acquired a flag or phase")
    word[edge], word[edge + 1], flux[edge] = term.left, term.right, term.flux
    return tuple(word), tuple(flux)


def apply_word(state, path):
    for edge in path:
        state = exchange(state, edge)
    return state


def antisymmetrize(word):
    initial = word, (0,) * (len(word) - 1)
    perms = [(), (0,)] if len(word) == 2 else [(), (0,), (1,), (0, 1), (1, 0), (0, 1, 0)]
    if len(word) == 3:
        require(
            apply_word(initial, (0, 1, 0)) == apply_word(initial, (1, 0, 1)),
            "Braid leaves distinguishable flux on this path",
        )
    column = Counter()
    for steps in perms:
        end = apply_word(initial, steps)
        require(apply_word(end, reversed(steps)) == initial, "Inverse failed")
        column[end] += (-1) ** len(steps)
    return {state: value for state, value in column.items() if value}


def sector_counts(n):
    rates = Counter()
    for word in product(range(1, 6), repeat=n):
        column = antisymmetrize(word)
        p = Fraction(sum(c * c for c in column.values()), factorial(n) ** 2)
        require(
            p == (Fraction(1, factorial(n)) if len(set(word)) == n else 0),
            "Dressed alternating projection differs from the predicted click",
        )
        if p:
            rates[sum(label <= 3 for label in word)] += p
    require(all(x.denominator == 1 for x in rates.values()), "Unexpected angular multiplicity")
    return {
        "input_words": 5**n,
        "mixed_input_herald": str(sum(rates.values()) / 5**n),
        "sum_of_herald_probabilities_over_sharp_inputs_by_colour_count": {
            str(k): int(v) for k, v in sorted(rates.items())
        },
    }


def scan(owner_cap):
    # (i,j) needs i distinct colour stocks, and one more owner if j>0: that owner may hold
    # the weak determinant double. This is a capacity bound, before antisymmetric selection.
    parts = [(i, j) for i in range(4) for j in range(3) if i + int(j != 0) <= owner_cap]
    tested = passing = with_double = 0
    accepted = []
    for mask in product((False, True), repeat=len(parts)):
        candidate = [part for part, included in zip(parts, mask, strict=True) if included]
        if WEAK_SINGLE not in candidate:
            continue
        tested += 1
        found = directions(3, candidate)
        if not found:
            continue
        require(found == {(2, -3)}, "A nontrivial second charge direction passed")
        passing += 1
        with_double += all(p in candidate for p in ((0, 2), (1, 0)))
        accepted.append(candidate)
    return {
        "component_sets_with_weak_single_tested": tested,
        "all_six_traces_pass": passing,
        "also_contain_colour_single_and_registered_weak_double": with_double,
        "accepted_sets": accepted,
    }


def phase_return(word, offset_per_single=0):
    # D|E> = exp(i*pi*E/3)|E>, applied after the herald, followed by the same joint
    # alternating projector. Within a fixed input orbit its range is a single line.
    column = antisymmetrize(word)
    phase = Counter()
    for (final, flux), weight in column.items():
        extra = offset_per_single * (int(final[0] != 0) - int(word[0] != 0))
        phase[(flux[0] + extra) % 6] += weight**2
    roots = ((1, 0), (1, 1), (0, 1), (-1, 0), (-1, -1), (0, -1))  # 1 and omega=e^(2pi i/3)
    x = sum(weight * roots[k][0] for k, weight in phase.items())
    y = sum(weight * roots[k][1] for k, weight in phase.items())
    return str(Fraction(x * x - x * y + y * y, sum(phase.values()) ** 2))


def report():
    scanned = {str(n): scan(n) for n in (2, 3)}
    require(
        scanned["2"]["all_six_traces_pass"] == 0 and scanned["3"]["all_six_traces_pass"] == 2,
        "Different alternatives to the three-owner exterior components",
    )
    for q1, q2 in product(range(1, 6), repeat=2):
        q = swap_term(q1, q2, 0).flux
        for offset in (-2, 1):
            require(
                q == (CHARGE_THIRDS[q2] + offset) - (CHARGE_THIRDS[q1] + offset),
                "Common offset shows on a single/single exchange",
            )
    probes = [(1, 2, 3), (1, 2, 4), (1, 2, 5), (1, 4, 5), (1, 0)]
    return {
        "release": "20261203-electric-seams-v1",
        "level1": selected_path(),
        "exterior_herald": {str(n): sector_counts(n) for n in (2, 3)},
        "component_capacity_scan": scanned,
        "herald_return_after_seam_phase_at_pi_over_three": {
            " ".join(map(str, word)): phase_return(word) for word in probes
        },
        "all_25_single_single_exchange_currents_are_offset_invariant": True,
        "one_third_upward_charge_per_load_offset_colour_vacancy_control": phase_return(
            (1, 0), offset_per_single=1
        ),
    }


if __name__ == "__main__":
    output = json.dumps(report(), indent=2) + "\n"
    if "--verify" in sys.argv:
        require(output == (HERE / "exterior.json").read_text(), "Exterior receipt changed")
        print("Verified the path, all rooted permutation columns, traces and seam-phase responses.")
    else:
        print(output, end="")
