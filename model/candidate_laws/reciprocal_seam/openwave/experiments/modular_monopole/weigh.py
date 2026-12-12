"""Read all source apertures and test their implied enclosed mass on Reciprocal Seam."""

from argparse import ArgumentParser
from collections import Counter, defaultdict
from fractions import Fraction as Q
from functools import cache
from itertools import product
import json
from pathlib import Path

from sympy import Matrix, factorint

from ....electric import CHARGE_THIRDS
from ...row_26.four_routes.guards import census, coarse_rule, load
from ...row_26.guard_reconstruction import sphere_transfer as sphere
from ...row_26.guard_reconstruction.work import REFINEMENTS
from ..modular_shell_response.guards import compensation_tree, electric_trace, indicator
from ..shared_source_closure.native_aperture import depths, initial_field, local_history
from . import transfer

HERE = Path(__file__).resolve().parent
SOURCE = HERE.parent / "shared_source_closure" / "comparisons.json"
CUTS = (3000, 7904)
# Source order is checked against the actual booking below.
HUB, PARTNER, NEXT, LEFT, HOME, RIGHT = range(6)


def require(test, detail):
    if not test:
        raise ValueError(detail)


def records():
    """Keep orientation out of acceptance and in the electrical matching control."""
    s = json.loads(SOURCE.read_bytes())["paired_guard_preparation"]
    owners = s["owners"]
    schedule = sphere.booking(sphere.TARGET)
    book, openings = census(schedule, [schedule[2], schedule[4]], coarse_rule())
    slots = [(owners.index(a), owners.index(b)) for a, b in schedule]
    require(
        book["owners"] == owners
        and slots
        == [(HUB, RIGHT), (HUB, LEFT), (HUB, PARTNER), (NEXT, LEFT), (NEXT, HOME)],
        "Changed roles",
    )
    words = [w for c in openings for w in product(*(REFINEMENTS[v] for v in c))]
    marks = {
        tuple(w): k
        for name, k in (("off_diagonal", 1), ("diagonal", -1))
        for w in s[name]
    }
    require(
        len(set(words)) == len(words) == book["both_birth_weight"] == 132
        and set(marks) <= set(words)
        and Counter(marks.values()) == {-1: 4, 1: 4},
        "Opening or arm support",
    )
    return owners, slots, words, Matrix([marks.get(w, 0) for w in words])


def constraints(words, slots):
    charges = [tuple(CHARGE_THIRDS[v] for v in w) for w in words]
    codes = [
        (q, electric_trace(w, slots, slots[0]))
        for w, q in zip(words, charges, strict=True)
    ]
    weak = Matrix.vstack(
        indicator(codes), *(indicator([w[i] for w in words]) for i in range(6))
    )
    single = Matrix.vstack(
        *(
            indicator([(e, w[i]) for e, w in zip(codes, words, strict=True)])
            for i in (LEFT, RIGHT)
        )
    )
    basis = Matrix.hstack(*single.nullspace())
    require(
        weak * basis == Matrix.zeros(weak.rows, basis.cols), "Inconsistent matching"
    )
    # With the charge vector fixed, both complementary birth pairs are fixed.
    # The allowed guards in a class form a full rectangular table.
    sectors = defaultdict(set)
    for w, q in zip(words, charges, strict=True):
        sectors[q].add((w[LEFT], w[RIGHT]))
    require(
        len(sectors) == len(set(codes)),
        "Charge classes no longer resolve electric tapes",
    )
    shapes = Counter()
    for cells in sectors.values():
        a, b = map(set, zip(*cells))
        require(set(product(a, b)) == cells, "A conditioned guard table has a hole")
        shapes[len(a), len(b)] += 1
    require(
        sum((a - 1) * (b - 1) * n for (a, b), n in shapes.items()) == basis.cols,
        "Wrong dimension for rectangular switches",
    )
    return charges, single, weak, basis, shapes


def score(histories, labels):
    """Rows of the first variation, exactly in the logarithms of primes.

    Input histories are conditional on the opening and carry Born weights.
    The constant log(number of openings) cancels on normalized tangents.
    """
    counts = Counter()
    for bank, tag in zip(histories, labels, strict=True):
        for h, p in bank.items():
            counts[h, tag] += p
    require(sum(counts.values()) == len(histories), "Lost probability")
    rows = defaultdict(lambda: [Q(0)] * len(histories))
    for i, (bank, tag) in enumerate(zip(histories, labels, strict=True)):
        for h, p in bank.items():
            n = counts[h, tag]
            for sign, value in ((-1, n.numerator), (1, n.denominator)):
                for prime, power in factors(value):
                    rows[prime][i] += sign * p * power
    return len(counts), {k: Matrix([v]) for k, v in rows.items()}


@cache
def factors(n):
    return [(int(prime), int(power)) for prime, power in factorint(n).items()]


def partition(labels):
    ids = {}
    return tuple(ids.setdefault(x, len(ids)) for x in labels)


def included(group):
    return {LEFT, RIGHT} <= set(group) and not {HUB, PARTNER}.intersection(group)


def check_price(prices, basis, expected):
    zero = Matrix.zeros(1, basis.cols)
    for k in set(prices) | {2}:
        actual = prices[k] * basis if k in prices else zero
        require(
            actual == (expected if k == 2 else zero), f"Unexpected log({k}) response"
        )


def arm_distance(histories, labels, marks):
    delta = Counter()
    for bank, tag, sign in zip(histories, labels, marks, strict=True):
        if sign:
            for h, p in bank.items():
                delta[h, tag] += int(sign) * p
    return sum(map(abs, delta.values()), Q(0)) / 8


def source_panel(owners, slots, words, marks, charges, basis, weak, tree, donors, at):
    """Check every source menu, retaining the electric references at its endpoints."""

    def labels(group, sites):
        edges = sorted({tuple(sorted((a, b))) for a in sites for b in at(a)})
        return partition(
            initial_field(q, owners, donors, tree, sites, edges) for q in charges
        )

    def history(group):
        return [local_history(w, slots, group) for w in words]

    # Outside records from this preparation see only the two guard charges.
    # In particular the outside cannot split the redundant first sign.
    outside = set(tree) - set(owners)
    bg = labels((), outside)
    by_pair = {}
    for q, tag in zip(charges, bg, strict=True):
        pair = q[LEFT], q[RIGHT]
        require(
            by_pair.setdefault(pair, tag) == tag,
            "Additional electric information outside",
        )

    # Either both initial guard stocks are resolved, or the whole menu is a
    # channel from one guard and the fixed electrical class. The private stock
    # is also recorded by the hub at the booked swap.
    flag = Matrix([[-int(load(w[LEFT]) == load(w[RIGHT]) == 1) for w in words]])
    price = flag * basis
    require(any(price) and (flag * marks)[0] == 2, "Blind control")
    weak_basis = Matrix.hstack(*weak.nullspace())
    masks, weak_changes = [], []
    for take in product((False, True), repeat=6):
        group = tuple(i for i, bit in enumerate(take) if bit)
        sites = {owners[i] for i in group}
        histories = history(group)
        initial = labels(group, sites)
        expected = price if included(group) else Matrix.zeros(1, basis.cols)
        size, prices = score(histories, initial)
        check_price(prices, basis, expected)
        if any(any(v * weak_basis) for v in prices.values()):
            weak_changes.append(group)
        # Check all possible extensions by outside initial readings. Either
        # the additional label is already known or one conditioned marginal
        # determines the distribution for every possible extension.
        known = {}
        single = LEFT if LEFT in group else RIGHT
        with_both = LEFT in group and (RIGHT in group or HUB in group)
        for w, q, bank, tag, extra in zip(
            words, charges, histories, initial, bg, strict=True
        ):
            if with_both:
                for h in bank:
                    require(
                        known.setdefault((h, tag), extra) == extra,
                        "Undetermined exterior",
                    )
            else:
                key = q, w[single]
                require(
                    known.setdefault(key, (bank, tag, extra)) == (bank, tag, extra),
                    "A single-guard channel reads a correlation",
                )
        # A separate mixture with the same single-stock and global electric
        # distributions distinguishes the two definitions of control.
        masks.append(
            dict(
                group=group,
                histories=size,
                sees_charge=included(group),
                arm_total_variation=str(arm_distance(histories, initial, marks)),
            )
        )
    return dict(
        menus=masks,
        responsive_on_weaker_control=weak_changes,
        charge_rank=price.rank(),
        kernel_dimension=basis.cols - price.rank(),
        off_diagonal_minus_diagonal_in_bits=str(Q(int((flag * marks)[0]), 4)),
        slope_in_bits=str(Q(int((flag * marks)[0]), len(words))),
        conditional_directions=basis.cols,
        weaker_directions=weak_basis.cols,
    )


def aperture_panel(archive, cut, owners, stop=5):
    at = sphere.services(sphere.mounted_rows(archive, cut))
    require(sphere.is_source(sphere.TARGET, at), "Wrong primary ordering")
    incident = {tuple(sorted((a, b))) for a in owners for b in at(a)}
    tree, donors = compensation_tree(at, owners, incident)
    distances = [depths(a, at, stop) for a in owners]
    # The intersection is exhaustive. Without both guards the charge
    # vanishes by the separately enumerated history calculation.
    possible = distances[LEFT].keys() & distances[RIGHT].keys()
    positive = []
    all_centres = []
    nested = []
    for radius in range(stop + 1):
        centres = []
        for x in sorted(possible):
            group = tuple(
                i for i, ds in enumerate(distances) if ds.get(x, stop + 1) <= radius
            )
            if {LEFT, RIGHT} <= set(group):
                centres.append(x)
                if included(group):
                    reverse = set(depths(x, at, radius))
                    require(
                        reverse & set(owners) == {owners[i] for i in group},
                        "Asymmetric path",
                    )
                    positive.append(
                        dict(radius=radius, home=x, owners=len(reverse), menu=group)
                    )
        all_centres.append(centres)
        ball = set(depths(owners[HOME], at, radius))
        group = tuple(i for i, a in enumerate(owners) if a in ball)
        nested.append(
            dict(
                radius=radius, owners=len(ball), menu=group, sees_charge=included(group)
            )
        )
    return (
        at,
        tree,
        donors,
        dict(
            centres_seeing_both_by_radius=[len(xs) for xs in all_centres],
            centres_with_charge=positive,
            nested_home=nested,
        ),
        all_centres,
    )


def run(archive):
    owners, slots, words, marks = records()
    charges, single, weak, basis, shapes = constraints(words, slots)
    require(not any(single * marks), "Held change broke a matched marginal")
    panels = [aperture_panel(archive, cut, owners) for cut in CUTS]
    at, tree, donors, panel, seen = panels[0]
    require(panels[0][1:] == panels[1][1:], "The two cuts give different apertures")
    require(
        all(at(a) == panels[1][0](a) for a in tree), "Background preparation differs"
    )
    source = source_panel(
        owners, slots, words, marks, charges, basis, weak, tree, donors, at
    )
    return dict(
        release="20261203-electric-seams-v1",
        manifests=sphere.MANIFESTS,
        opening_count=len(words),
        owners=owners,
        classes_by_guard_table={f"{a}x{b}": n for (a, b), n in sorted(shapes.items())},
        source=source,
        stations=panel,
        radial_controls=transfer.profiles(),
        distinct_dust_control=transfer.dust(),
    )


def main():
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("--archive", type=Path, default=sphere.DEFAULT)
    cli.add_argument("--verify", action="store_true")
    args = cli.parse_args()
    data = json.dumps(run(args.archive), indent=2) + "\n"
    if args.verify:
        require(data == (HERE / "readings.json").read_text(), "Changed comparison")
        print(
            "Verified all six-owner apertures, both cuts and the signed source comparisons."
        )
    else:
        print(data, end="")


if __name__ == "__main__":
    main()
