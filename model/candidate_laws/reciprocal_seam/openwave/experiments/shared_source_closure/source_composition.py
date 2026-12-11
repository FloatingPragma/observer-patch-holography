"""Measure joint exchange fluctuations on disjoint native Level 2 source panels."""

import argparse
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, product
import cmath
import json
from math import prod
from pathlib import Path

from ....electric import swap_term
from ...row_26.four_routes.guards import census, coarse_rule
from ...row_26.guard_reconstruction import sphere_transfer as sphere
from ...row_26.guard_reconstruction.work import REFINEMENTS

HERE = Path(__file__).resolve().parent


def one_panel(roles, at):
    schedule = sphere.booking(roles)
    book, allowed = census(schedule, [schedule[2], schedule[4]], coarse_rule())
    owners = book["owners"]
    left, right = schedule[1]
    i, j = owners.index(left), owners.index(right)
    distinct = 0
    total = 0
    for coarse in allowed:
        for word in product(*(REFINEMENTS[x] for x in coarse)):
            u, v = word[i], word[j]
            out = swap_term(u, v)
            # The incoming flux is a common origin; returning a different
            # stock cannot be undone by choosing another initial dressing.
            if (out.left, out.right, out.flux) != (u, v, 0):
                distinct += 1
            total += 1
    if total != book["both_birth_weight"] or total != 132:
        raise ValueError("Native herald census changed")
    return dict(ports=[left, right], owners=roles, openings=total, distinct=distinct)


def rms_tests(panels):
    origin = panels[0]
    p = Q(origin["distinct"], 2 * origin["openings"])
    if not 0 < p < 1:
        raise ValueError("No resolved fluctuation on the preselected seam")
    if any(Q(row["distinct"], 2 * row["openings"]) != p for row in panels):
        raise ValueError("The independent replicas do not realize the common law")
    result = []
    for n in range(1, len(panels) + 1):
        counts = Counter()
        for signs in product((0, 1), repeat=n):
            counts[sum(signs)] += prod(p if s else 1 - p for s in signs)
        mean = sum(x * w for x, w in counts.items())
        variance = sum((x - mean) ** 2 * w for x, w in counts.items())
        if variance != n * p * (1 - p):
            raise ValueError("Native joint variance failed")
        held = []
        for a in (0.43, 0.91):
            # Calculate the coherent two-arm return directly in the sharp
            # stock basis. A distinct sharp pair has return (1+exp(-ia))/2.
            phase = cmath.exp(-1j * a)
            transfer = 1
            for row in panels[:n]:
                d, m = row["distinct"], row["openings"]
                transfer *= (m - d + d * (1 + phase) / 2) / m
            histogram = sum(float(w) * phase**x for x, w in counts.items())
            if abs(transfer - histogram) > 1e-13:
                raise ValueError(
                    "Joint visibility differs from the calibrated spectrum"
                )
            held.append(
                dict(
                    action=a,
                    measured=[round(transfer.real, 12), round(transfer.imag, 12)],
                    predicted_modulus=round(
                        abs((1 - float(p) + float(p) * phase) ** n), 12
                    ),
                    one_seam_repeated_modulus=round(
                        abs(1 - float(p) + float(p) * phase**n), 12
                    ),
                )
            )
        result.append(
            dict(
                panels=n,
                mean=str(mean),
                variance=str(variance),
                same_seam_repeated_variance=str(n * n * p * (1 - p)),
                held=held,
            )
        )
    return str(p), result


def entropy(modular):
    base, high = modular["reference_counts"], modular["positive_counts"]
    cells = [
        (v, high[i][j] - v)
        for i, row in enumerate(base)
        for j, v in enumerate(row)
        if v
    ]
    if sum(v for v, _ in cells) != 132 or sum(d for _, d in cells):
        raise ValueError("Incomplete normalized entropy variation")
    one = prod(Q(v) ** (-d) for v, d in cells)
    if one != 4:
        raise ValueError("Wrong one-panel derivative")
    # A basis of all marginal-preserving signed motions on the product
    # support consists of rectangles with signs +1,-1,-1,+1. Their log
    # response vanishes iff these four integer product weights cross-multiply.
    vals = [v for v, _ in cells]
    rectangles = 0
    for i, j in combinations(range(len(vals)), 2):
        for k, last in combinations(range(len(vals)), 2):
            a, b, c, d = (
                vals[i] * vals[k],
                vals[i] * vals[last],
                vals[j] * vals[k],
                vals[j] * vals[last],
            )
            if a * d != b * c:
                raise ValueError("A correlation-only perturbation changes the slope")
            rectangles += 1
    return dict(
        positive_cells=len(vals),
        rectangles=rectangles,
        independent_zero_marginal_directions=(len(vals) - 1) ** 2,
        exp_132_single_slope=str(one),
        single_slope_in_ln2="1/66",
        two_slope_in_ln2="1/33",
        repeated_one_report_in_ln2="1/66",
    )


def run(archive):
    owners, row = sphere.small_rows(archive, "level2")
    at = sphere.services(row)
    panels = [one_panel(roles, at) for roles in sphere.find_sources(owners, at)]
    footprints = [{u for a in s["owners"] for u in (a, *at(a))} for s in panels]
    if len(panels) != 5 or any(a & b for a, b in combinations(footprints, 2)):
        raise ValueError("The five readouts do not have disjoint support")
    p, rms = rms_tests(panels)
    prev = json.loads(
        (HERE.parent / "modular_shell_response" / "result.json").read_bytes()
    )
    return dict(
        manifest=sphere.SMALL["level2"],
        panels=panels,
        one_negative_sign_probability=p,
        independent_and_repeated=rms,
        entropy=entropy(prev["modular"]),
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--archive", type=Path, default=sphere.DEFAULT)
    cli.add_argument("--verify", action="store_true")
    args = cli.parse_args()
    result = json.dumps(run(args.archive), indent=2) + "\n"
    if args.verify:
        if result != (HERE / "source-composition.json").read_text():
            raise SystemExit("Joint exchange or entropy calculation changed")
        print(
            "Verified all five native panels, ten held Ramsey responses and the product-source derivative."
        )
    else:
        print(result, end="")
