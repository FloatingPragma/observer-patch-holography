"""Find the smallest enrolled aperture for the guard contrast and read its local history."""

import argparse
from collections import Counter, deque
from fractions import Fraction as Q
from itertools import product
import json
from pathlib import Path

from sympy import factorint

from ....electric import CHARGE_THIRDS, repair_terms, swap_term
from ...row_26.four_routes.guards import census, coarse_rule
from ...row_26.guard_reconstruction import sphere_transfer as sphere
from ...row_26.guard_reconstruction.work import REFINEMENTS
from ..modular_shell_response.guards import compensation_tree

HERE = Path(__file__).resolve().parent


def depths(start, at, stop):
    result = {start: 0}
    queue = deque([start])
    while queue:
        a = queue.popleft()
        if result[a] < stop:
            for b in at(a):
                if b not in result:
                    result[b] = result[a] + 1
                    queue.append(b)
    return result


def select(at, owners, menus, guards, stop):
    distances = {a: depths(a, at, stop) for a in owners}
    homes = distances[guards[0]].keys() & distances[guards[1]].keys()
    positive, tried = [], 0
    for home in sorted(homes):
        start = max(distances[a][home] for a in guards)
        for radius in range(start, stop + 1):
            tried += 1
            menu = tuple(
                a for a in owners if distances[a].get(home, stop + 1) <= radius
            )
            if menu in menus:
                positive.append((radius, home, menu))
    if not positive:
        raise ValueError("No enrolled ball retains the source")
    return sorted(positive), tried, len(homes)


def initial_field(charges, owners, donors, tree, ball, aperture_edges):
    # This is the same spanning-tree solution of Gauss's law as the source
    # preparation. Keep each actual oriented edge reading available to the ball.
    count = -sum(charges)
    if not 0 <= count <= len(donors):
        raise ValueError("Unbalanced preparation")
    demand = Counter(dict(zip(owners, charges, strict=True)))
    demand.update(donors[:count])
    reported = tuple(demand[a] for a in sorted(ball))
    edges = {}
    for a in reversed(tree):
        b = tree[a]
        if b is not None:
            edge = tuple(sorted((a, b)))
            edges[edge] = demand[a] if edge[0] == a else -demand[a]
            demand[b] += demand[a]
        elif demand[a]:
            raise ValueError("Gauss preparation has net charge")
    return reported, tuple(edges.get(e, 0) for e in aperture_edges)


def local_history(word, slots, inside):
    """All recorded local stock, collar and electric increments, with hidden outcomes summed."""

    def project(w):
        return tuple(w[i] for i in inside)

    branches = [(word, (project(word),), Q(1))]
    for t, (i, j) in enumerate([*slots, slots[0], slots[0]]):
        following = []
        for state, history, p in branches:
            pair = (state[i], state[j])
            terms = repair_terms(*pair) if t < len(slots) else (swap_term(*pair),)
            for term in terms:
                new = list(state)
                new[i], new[j] = term.left, term.right
                meter = (term.flux, term.collar) if i in inside or j in inside else ()
                following.append(
                    (
                        tuple(new),
                        history + ((project(new), meter),),
                        p * Q(term.amplitude) ** 2,
                    )
                )
        branches = following
    output = Counter()
    for _, history, p in branches:
        output[history] += p
    if sum(output.values()) != 1:
        raise ValueError("A trial outcome was discarded")
    return output


def slope(count, shift):
    # A distribution of conditional Born histories can have rational counts.
    # Keep prime exponents of exp(132 dS) to avoid logarithmic roundoff.
    exponents = Counter()
    for outcome, n in count.items():
        d = shift[outcome]
        if d:
            n = Q(n)
            for sign, integer in ((-1, n.numerator), (1, n.denominator)):
                for prime, multiplicity in factorint(integer).items():
                    exponents[int(prime)] += sign * multiplicity * d
    return {str(k): str(v) for k, v in sorted(exponents.items()) if v}


def read(archive):
    source = json.loads((HERE / "comparisons.json").read_bytes())[
        "paired_guard_preparation"
    ]
    owners = source["owners"]
    # The two guards are named by the source acquisition. Construct the four
    # positive load menus checked by the independent 64-menu reduction.
    guards = [sphere.TARGET[2], sphere.TARGET[-1]]
    (maximal,) = source["retained_record_audit"]["maximal_positive_load_menus"]
    others = sorted(set(maximal) - set(guards))
    menus = {
        tuple(sorted(guards + [a for a, take in zip(others, flags) if take]))
        for flags in product((False, True), repeat=len(others))
    }
    schedule = sphere.booking(sphere.TARGET)
    book, openings = census(schedule, [schedule[2], schedule[4]], coarse_rule())
    if book["owners"] != owners:
        raise ValueError("Native source identity differs")
    slots = [(owners.index(a), owners.index(b)) for a, b in schedule]
    signs = {
        tuple(w): v
        for arm, v in (("off_diagonal", 1), ("diagonal", -1))
        for w in source[arm]
    }
    previous = None
    for cut in (3000, 7904):
        at = sphere.services(sphere.mounted_rows(archive, cut))
        positive, tried, homes = select(at, owners, menus, guards, 16)
        radius, home, retained = positive[0]
        ball = set(depths(home, at, radius))
        if tuple(sorted(ball.intersection(owners))) != retained:
            raise ValueError(
                "Receiver return paths disagree with the source-side search"
            )
        edges = sorted({tuple(sorted((a, b))) for a in ball for b in at(a)})
        bonds = sorted({tuple(sorted((a, b))) for a in owners for b in at(a)})
        tree, donors = compensation_tree(at, owners, bonds)
        panel = [positive, tried, homes, sorted(ball), edges, tree, donors]
        if previous is not None and panel != previous:
            raise ValueError(
                "The cuts do not reproduce the aperture and Gauss preparation"
            )
        previous = panel
    inside = [owners.index(a) for a in retained]
    cut_edges = [k for k, (a, b) in enumerate(edges) if (a in ball) != (b in ball)]
    cut_visits = [
        k
        for k, (i, j) in enumerate([*slots, slots[0], slots[0]])
        if (i in inside) != (j in inside)
    ]
    records = {
        key: (Counter(), Counter())
        for key in (
            "local_history",
            "local_history_and_initial_Gauss",
            "also_first_exterior_birth_sign",
            "boundary_electric_and_collar",
        )
    }
    for coarse, (pair, _) in openings.items():
        for word in product(*(REFINEMENTS[x] for x in coarse)):
            initial = initial_field(
                [CHARGE_THIRDS[x] for x in word], owners, donors, tree, ball, edges
            )
            for h, p in local_history(word, slots, inside).items():
                rim = (
                    tuple(initial[1][k] for k in cut_edges),
                    tuple(h[1 + k][1] for k in cut_visits),
                )
                variants = (h, (h, initial), (h, initial, pair[0]), rim)
                for (counts, shift), key in zip(
                    records.values(), variants, strict=True
                ):
                    counts[key] += p
                    shift[key] += signs.get(tuple(word), 0) * p
    for counts, shift in records.values():
        if (
            sum(counts.values()) != book["both_birth_weight"]
            or sum(shift.values()) != 0
        ):
            raise ValueError("Incomplete source distribution")
    return dict(
        manifests=sphere.MANIFESTS,
        search_max_hops=16,
        possible_centres=homes,
        balls_containing_both_guards=tried,
        positive_balls=positive,
        chosen_home=home,
        radius=radius,
        ball=sorted(ball),
        source_owners=list(retained),
        initial_electric_ports=edges,
        exterior_electric_ports=[edges[i] for i in cut_edges],
        schedule=schedule,
        menus={
            name: dict(
                histories=len(counts),
                exp_132_dS_prime_exponents=slope(counts, shift),
                total_variation_between_four_word_arms=str(
                    sum(map(abs, shift.values()), Q(0)) / 8
                ),
            )
            for name, (counts, shift) in records.items()
        },
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--archive", type=Path, default=sphere.DEFAULT)
    cli.add_argument("--verify", action="store_true")
    args = cli.parse_args()
    result = json.dumps(read(args.archive), indent=2) + "\n"
    if args.verify:
        if result != (HERE / "native-balls.json").read_text():
            raise SystemExit("Native aperture or record derivative differs")
        print(
            "Verified both native cuts, the smallest enrolled aperture and its complete recorded histories."
        )
    else:
        print(result, end="")
