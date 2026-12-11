"""Read an exterior birth collar and price its message in an independent ordinary code."""

import argparse
from collections import Counter
from dataclasses import dataclass
from fractions import Fraction as Q
from itertools import product
import json
from pathlib import Path

from sympy import factorint
from ....electric import CHARGE_THIRDS, repair_terms
from ...row_26.four_routes.guards import census, coarse_rule
from ...row_26.guard_reconstruction import sphere_transfer as sphere
from ...row_26.guard_reconstruction.work import REFINEMENTS
from ..modular_shell_response.guards import compensation_tree
from .boundary_readers import read_ports
from .native_aperture import depths, initial_field, local_history

HERE = Path(__file__).resolve().parent


def collars(word, slots):
    # Keep the stock from each possible source branch. Reading the sign at
    # the named comparison must work for every coin and every final placement.
    states = {word}
    messages = []
    for k, (i, j) in enumerate(slots):
        afterwards, signs = set(), set()
        for state in states:
            for term in repair_terms(state[i], state[j]):
                new = list(state)
                new[i], new[j] = term.left, term.right
                afterwards.add(tuple(new))
                signs.add(term.collar[1] if term.collar is not None else None)
        if k in (2, 4):
            if len(signs) != 1 or not signs <= {-2, 2}:
                raise ValueError(
                    "The named exterior comparison did not return a sharp sign"
                )
            messages.append(signs.pop())
        states = afterwards
    return messages


def price(reference, arms):
    # Each weight is a number of arms or ordinary openings, including Born
    # branch weights. The code lengths are fixed from the ordinary bank alone.
    home = Counter()
    for (h, b), n in reference.items():
        home[h] += n
    completions = Counter(h for h, _ in reference)
    total = sum(home.values())
    coefficients = Counter()
    for (h, b), delta in arms.items():
        if not delta:
            continue
        inverse = Q(home[h], reference[h, b])
        for k, integer in ((1, inverse.numerator), (-1, inverse.denominator)):
            for prime, power in factorint(integer).items():
                coefficients[int(prime)] += k * power * delta / 4
    return dict(
        interior_histories=len(home),
        joint_histories=len(reference),
        histories_by_completion_count=dict(
            sorted(Counter(completions.values()).items())
        ),
        ordinary_joint_probabilities={
            str(mass): n for mass, n in sorted(
                Counter(Q(k, total) for k in reference.values()).items()
            )
        },
        reference_is_proportional_to_completions=all(
            Q(weight, total) == Q(completions[h], len(reference))
            for h, weight in home.items()
        ),
        arm_difference_by_log_prime={
            str(k): str(v) for k, v in sorted(coefficients.items()) if v
        },
    )


@dataclass
class RimSample:
    schedule: list
    rim: tuple
    exterior_owner: int
    records: list
    first_sign: Counter
    cross_calibration: Counter


def acquire(archive, cut, small, source):
    at = sphere.services(sphere.mounted_rows(archive, cut))
    owners = source["owners"]
    schedule = sphere.booking(sphere.TARGET)
    book, openings = census(schedule, [schedule[2], schedule[4]], coarse_rule())
    marked = {
        tuple(w): s
        for side, s in (("off_diagonal", 1), ("diagonal", -1))
        for w in source[side]
    }
    ball = set(depths(small["chosen_home"], at, small["radius"]))
    if any(v in ball for v in schedule[2]) or book["owners"] != owners:
        raise ValueError("The first emitter must be outside the source ball")
    edges = sorted({tuple(sorted((a, b))) for a in ball for b in at(a)})
    rim = tuple(sorted(schedule[1]))
    if list(rim) not in small["exterior_electric_ports"]:
        raise ValueError("The source survey must cross the named rim port")
    (exterior_slot,) = [k for k, station in enumerate(rim) if station not in ball]
    tree, donors = compensation_tree(
        at, owners, {tuple(sorted((a, b))) for a in owners for b in at(a)}
    )
    slots = [(owners.index(a), owners.index(b)) for a, b in schedule]
    inside = [i for i, a in enumerate(owners) if a in ball]
    bank = []
    base_sign = Counter()
    cross_calibration = Counter()
    for coarse in openings:
        for word in product(*(REFINEMENTS[v] for v in coarse)):
            first, second = collars(word, slots)
            base_sign[first] += 1
            ports = read_ports(word, owners, donors, tree, ball, [rim], schedule)
            # Both instruments run on the same opening. The initial endpoint
            # reading is sharp before either birth collar is written.
            initial_visits = {h[0][0] for h, weight in ports if weight}
            (visit,) = initial_visits
            charge, flux = CHARGE_THIRDS[visit[exterior_slot]], visit[2]
            cross_calibration[charge, first] += 1
            gauss = initial_field(
                [CHARGE_THIRDS[x] for x in word], owners, donors, tree, ball, edges
            )
            for history, p in local_history(word, slots, inside).items():
                bank.append(((gauss, history), first, second, charge, flux, marked.get(word, 0), p, word))
    return RimSample(schedule, rim, rim[exterior_slot], bank, base_sign, cross_calibration)


def evaluate(archive, cut, small, source):
    sample = acquire(archive, cut, small, source)
    bank, base_sign = sample.records, sample.first_sign
    banks = {
        name: (Counter(), Counter())
        for name in ("first_collar", "rim_charge", "rim_flux", "second_collar", "blank", "shuffled")
    }
    n = sum(base_sign.values())
    for h, first, second, charge, flux, sign, p, _ in bank:
        menus = dict(
            first_collar=[(first, 1)],
            rim_charge=[(charge, 1)],
            rim_flux=[(flux, 1)],
            second_collar=[(second, 1)],
            blank=[(0, 1)],
            shuffled=[(b, Q(k, n)) for b, k in base_sign.items()],
        )
        for name, messages in menus.items():
            baseline, shift = banks[name]
            for b, w in messages:
                baseline[h, b] += p * w
                shift[h, b] += sign * p * w
    if n != 132 or any(
        sum(base.values()) != n or sum(change.values())
        for base, change in banks.values()
    ):
        raise ValueError("Incomplete calibration or concentrated arms")
    completions = Counter(h for h, _ in banks["rim_charge"][0])
    by_arm = {"positive": Counter(), "negative": Counter()}
    for h, _, _, _, _, sign, p, _ in bank:
        if sign:
            by_arm["positive" if sign > 0 else "negative"][completions[h]] += p / 4
    if any(sum(arm.values()) != 1 for arm in by_arm.values()):
        raise ValueError("Incomplete source arms in the rim comparison")
    return dict(
        first_emitters=sample.schedule[2],
        second_emitters=sample.schedule[4],
        first_ordinary_marginal=dict(sorted(base_sign.items())),
        rim_port=sample.rim,
        exterior_charge_observer=sample.exterior_owner,
        ordinary_openings_by_charge_and_first_sign=[
            dict(charge_thirds=charge, collar_sign=sign, openings=k)
            for (charge, sign), k in sorted(sample.cross_calibration.items())
        ],
        rim_completion_probabilities={
            arm: {str(d): str(p) for d, p in sorted(counts.items())} for arm, counts in by_arm.items()
        },
        calibrated_messages={name: price(*pair) for name, pair in banks.items()},
    )


def run(archive):
    small = json.loads((HERE / "native-balls.json").read_bytes())
    source = json.loads((HERE / "comparisons.json").read_bytes())[
        "paired_guard_preparation"
    ]
    a, b = [evaluate(archive, cut, small, source) for cut in (3000, 7904)]
    if a != b:
        raise ValueError("The two release cuts disagree")
    return dict(manifests=sphere.MANIFESTS, **a)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--archive", type=Path, default=sphere.DEFAULT)
    cli.add_argument("--verify", action="store_true")
    args = cli.parse_args()
    result = json.dumps(run(args.archive), indent=2) + "\n"
    if args.verify:
        if result != (HERE / "outside-bit.json").read_text():
            raise SystemExit("The ordinary code or its held collar messages changed")
        print(
            "Verified exterior completions, ordinary weights and controls at both cuts."
        )
    else:
        print(result, end="")
