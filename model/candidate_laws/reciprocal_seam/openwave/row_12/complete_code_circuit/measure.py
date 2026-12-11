"""A charge-blind five-stock source, two enrolled circuits, and a weak-only arm comparison."""

import argparse
from collections import Counter
from fractions import Fraction
from hashlib import sha256
from itertools import permutations, product
import json
from math import factorial
from pathlib import Path

from ....electric import swap_term
from ...row_02.charged_recoil_grating import closed_rims as rings
from ..closed_components.measure import require, fetch_inputs, MANIFESTS

HERE = Path(__file__).resolve().parent
FIVE = (1, 2, 3, 4, 5)


def tour(layout, marker, orientation, table=None):
    stocks = list(layout)
    n = len(stocks)
    require(stocks[marker] == 0, "Marker must be vacant")
    flux = [0] * n
    for _ in range(n):
        for _ in range(n - 1):
            behind = (marker - orientation) % n
            i, j = (behind, marker) if orientation == 1 else (marker, behind)
            a, b = stocks[i], stocks[j]
            if table is None:
                term = swap_term(a, b)
                require(
                    (term.left, term.right, term.amplitude) == (b, a, 1),
                    "Different material column",
                )
                delta = term.flux
            else:
                delta = table[b] - table[a]
            flux[i] += delta
            stocks[i], stocks[j] = b, a
            marker = behind
    require(
        stocks == list(layout) and len(set(flux)) == 1,
        "Material or constant circulation failed",
    )
    return flux[0]


def response(label, occupied):
    layout = tuple(occupied) + (0,) * (10 - len(occupied))
    step = tour(layout, 9, 1)
    require(tour(layout, 9, -1) == -step, "Inverse orientation failed")
    return {
        "preparation": label,
        "closed_turn_raw_thirds": int(step),
        "matched_pointer_bright_sharp": str(Fraction(1 + int(step == 0), 2)),
        "visibility_seven_equal_adjacent_cycle_words": str(
            Fraction(max(7 - abs(step), 0), 7)
        ),
    }


def arm_comparison(star):
    # A full twist gives phases 1, omega, omega^2 on the *positions*
    # of a whole elementary charge, read with a cyclic material permutation.
    panels = {}
    for n in (2, 3):
        arms = []
        for word in product((0, 1), repeat=n):
            shifted = word[-1:] + word[:-1]
            z_before = sum(i * x for i, x in enumerate(word))
            z_after = sum(i * x for i, x in enumerate(shifted))
            residue = (z_after - z_before) % n
            require(residue == sum(word) % n, "Position commutator differs")
            arms.append(
                {
                    "positions": word,
                    "commutator_turn": str(Fraction(residue, n)),
                    "local_charges_in_weak_units": [-x for x in word],
                    "full_electric_turn_phase": 1,
                }
            )
        panels[str(n)] = arms
    return {"star": star, "arms": panels}


def acquire(archive):
    enrollment = json.loads((rings.HERE / "closed-enrollment.json").read_bytes())
    require(enrollment["manifest_sha256"] == rings.MANIFEST, "Wrong saved enrollment")
    if archive:
        require(
            rings.enroll(archive / "level202-r7904") == enrollment, "Gates do not match"
        )
        _, raw = fetch_inputs(archive, "level1")
        import struct

        rows = list(struct.iter_unpack("48B", raw["rows.u8"]))
        adjacent = list(struct.iter_unpack("<3I", raw["neighbors.u32"]))
        reverse = list(struct.iter_unpack("3B", raw["reverse.u8"]))
        home = next(
            a
            for a, peers in enumerate(adjacent)
            if all(
                rows[a][7] & (1 << s) and rows[b][7] & (1 << reverse[a][s])
                for s, b in enumerate(peers)
            )
        )
        star = [home, *adjacent[home]]
    else:
        star = json.loads((HERE / "observations.json").read_bytes())["weak_only"][
            "star"
        ]
    per_word = []
    for word in permutations(FIVE):
        layout = word + (0,) * 5
        result = [tour(layout, k, direction) for k in (5, 9) for direction in (-1, 1)]
        require(result == [0] * 4, "Complete basis turn left circulation")
        per_word.append(result[0])
    require(len(per_word) == factorial(5), "Missing determinant permutation")
    changes = {}
    for q in (Fraction(0), Fraction(1, 6), Fraction(1, 3), Fraction(2, 3), Fraction(1)):
        table = [0, q, q, q, 0, -1, -1]
        shifts = {tour(word + (0,) * 5, 9, 1, table) for word in permutations(FIVE)}
        require(shifts == {1 - 3 * q}, "Current differs from the complete-basis trace")
        displacement = shifts.pop()
        changes[str(q)] = {
            "facing_turn_in_weak_units": str(displacement),
            "ideal_sharp_fringe_visibility": int(displacement == 0),
        }
    return {
        "release": "20261203-electric-seams-v1",
        "manifest_sha256": rings.MANIFEST,
        "level1_manifest_sha256": MANIFESTS["level1"],
        "protocol_sha256": sha256((HERE / "PROTOCOL.md").read_bytes()).hexdigest(),
        "rings": [rings.TARGET, rings.REFERENCE],
        "booked_swaps_per_turn": 90,
        "signed_determinant_words": len(per_word),
        "registered_word_turns": dict(Counter(map(str, per_word))),
        "sharp_source_controls": [
            response(label, word)
            for label, word in [
                ("lower weak only", (5,)),
                ("one colour", (1,)),
                ("all five", FIVE),
                ("missing lower", FIVE[:-1]),
                ("missing colour", (1, 2, 4, 5)),
                ("duplicate colour", (1, 2, 3, 3, 4)),
                ("incoherent permutation mixture", FIVE),
            ]
        ],
        "changed_colour_couplings": changes,
        "weak_only": arm_comparison(star),
    }


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--archive", type=Path)
    p.add_argument("--write", action="store_true")
    a = p.parse_args()
    data = json.loads(json.dumps(acquire(a.archive)))
    out = HERE / "observations.json"
    if a.write:
        out.write_text(json.dumps(data, indent=2) + "\n")
    else:
        require(data == json.loads(out.read_bytes()), "Circuit readout differs")
    print(data["registered_word_turns"], data["changed_colour_couplings"])
