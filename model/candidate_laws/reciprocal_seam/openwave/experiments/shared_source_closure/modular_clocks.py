"""Compare the modular transition rates of the two fine guard records."""

import argparse
from collections import Counter
from fractions import Fraction as Q
from itertools import product
import json
from math import log
from pathlib import Path

from ....electric import CHARGE_THIRDS, swap_term
from ...row_26.four_routes.guards import census, coarse_rule
from ...row_26.guard_reconstruction import sphere_transfer as sphere
from ...row_26.guard_reconstruction.work import REFINEMENTS

HERE = Path(__file__).resolve().parent


def swap_guards(stocks, flux):
    for i, j, k in ((0, 1, 0), (1, 2, 1), (0, 1, 0)):
        term = swap_term(stocks[i], stocks[j], flux[k])
        stocks[i], stocks[j], flux[k] = term.left, term.right, term.flux


def run(archive):
    source = json.loads((HERE / "comparisons.json").read_bytes())[
        "paired_guard_preparation"
    ]
    owners = source["owners"]
    first, hub, last = sphere.TARGET[2], sphere.TARGET[0], sphere.TARGET[5]
    for cut in (3000, 7904):
        at = sphere.services(sphere.mounted_rows(archive, cut))
        if (
            not sphere.is_source(sphere.TARGET, at)
            or first not in at(hub)
            or last not in at(hub)
        ):
            raise ValueError("The guard transposition is absent")
    schedule = sphere.booking(sphere.TARGET)
    _, openings = census(schedule, [schedule[2], schedule[4]], coarse_rule())
    signed = {
        tuple(w): s
        for label, s in (("off_diagonal", 1), ("diagonal", -1))
        for w in source[label]
    }
    ordinary, delta = Counter(), Counter()
    roles = [owners.index(v) for v in (first, hub, last)]
    for coarse in openings:
        for word in product(*(REFINEMENTS[x] for x in coarse)):
            a, b, c = [word[k] for k in roles]
            state, flux = [a, b, c], [0, 0]
            swap_guards(state, flux)
            if state != [c, b, a] or flux != [CHARGE_THIRDS[c] - CHARGE_THIRDS[a]] * 2:
                raise ValueError(
                    "The native route changed the intermediate owner or lost its current"
                )
            swap_guards(state, flux)
            if state != [a, b, c] or flux != [0, 0]:
                raise ValueError("The return failed")
            ordinary[a, c] += 1
            delta[a, c] += signed.get(word, 0)
    if sum(ordinary.values()) != 132 or sum(delta.values()):
        raise ValueError("Unnormalized clock source")
    records = []
    for a, c in sorted(ordinary):
        if a >= c or (c, a) not in ordinary:
            continue
        odds = []
        for half in (Q(-1, 2), Q(0), Q(1, 2)):
            left = ordinary[a, c] + half * delta[a, c]
            right = ordinary[c, a] + half * delta[c, a]
            odds.append(Q(right, left))
        # exp(i t log ρ) acting on the directed transition has a signed
        # frequency log(p_reverse / p_forward). Test both nonzero signs.
        zero = odds[0] == odds[1] == odds[2] == 1
        if not zero and 1 in odds:
            raise ValueError("A transition switched through degeneracy")
        records.append(
            dict(
                stocks=[a, c],
                end_charges=[CHARGE_THIRDS[a], CHARGE_THIRDS[c]],
                reversed_to_forward_odds=list(map(str, odds)),
                positive_to_negative_gap_ratio=None
                if zero
                else round(log(odds[2]) / log(odds[0]), 12),
            )
        )
    return dict(
        manifests=sphere.MANIFESTS,
        guard_route=[first, hub, last],
        returned_sharp_openings=sum(ordinary.values()),
        support=len(ordinary),
        tilts=["-1/2", "0", "1/2"],
        clock_comparisons=records,
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--archive", type=Path, default=sphere.DEFAULT)
    cli.add_argument("--verify", action="store_true")
    args = cli.parse_args()
    result = json.dumps(run(args.archive), indent=2) + "\n"
    if args.verify:
        if result != (HERE / "modular-clocks.json").read_text():
            raise SystemExit("The modular clock comparison changed")
        print(
            "Verified the dressed transpositions and all occupied two-guard clock transitions."
        )
    else:
        print(result, end="")
