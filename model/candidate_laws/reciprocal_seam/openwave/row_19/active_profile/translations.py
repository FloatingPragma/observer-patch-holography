"""Locate the archive-derived response on complete translated two-guard apertures."""

import argparse
from collections import Counter
from fractions import Fraction as Q
from functools import cache
from itertools import product
import json
from pathlib import Path

from sympy import Matrix, factorint

from ...experiments.modular_shell_response.guards import indicator
from .measure import (
    CHARGE_THIRDS, HERE, REFINEMENTS, archived, census, check, coarse_rule,
    centred, compensation_tree, controls, depths, initial_field, load, local_history,
    sharp_charges, sphere,
)


def opening(row, archive, name):
    roles = sphere.TARGET
    schedule = sphere.booking(roles)
    slots = [(roles.index(a), roles.index(b)) for a, b in schedule]
    book, allowed = census(schedule, [schedule[2], schedule[4]], coarse_rule())
    entries = {}
    for w, (signs, _) in allowed.items():
        levels = [w[book["owners"].index(a)] for a in roles]
        for word in product(*(REFINEMENTS[level] for level in levels)):
            entries[word] = tuple(CHARGE_THIRDS[a] for a in word), signs
    words = tuple(sorted(entries))
    tags = tuple(entries[w] for w in words)
    basis, inverse = controls(words, tags)
    observed = archived(row, roles)
    charge = sharp_charges(archive, name, roles)
    hit = Matrix([int(list(map(load, w)) == observed["initial_loads_in_role_order"]
                      and list(entries[w][0]) == charge) for w in words])
    delta = (hit - basis * (inverse * hit)) / sum(hit)
    check(not any(basis.T * delta), "Ordinary price imbalance")
    return roles, slots, words, [tag[0] for tag in tags], tuple(map(Q, delta))


def windows(archive, cut, stop=5):
    row = sphere.mounted_rows(archive, cut)
    at = sphere.services(row)
    roles, slots, words, charges, delta = opening(row, archive, f"level202-r{cut}")
    check(sphere.is_source(roles, at), "Invalid source")
    incident = {tuple(sorted((u, v))) for u in roles for v in at(u)}
    # Three Gauss-balanced sharp backgrounds. A fourth comparison forgets the
    # initial electric menu while keeping the flux increments in the histories.
    fields = [compensation_tree(at, roots, incident)
              for roots in (sorted(roles), sorted(roles, reverse=True))]
    bonds = sphere.booking(roles)
    def via_partner(u):
        return [v for v in at(u) if u not in roles or u == roles[1]
                or (u, v) in bonds or (v, u) in bonds]
    fields.append(compensation_tree(via_partner, roles, incident))
    fixed = Matrix.vstack(indicator(charges), *(indicator(v) for v in zip(*words, strict=True)))
    kernel = Matrix.hstack(*fixed.nullspace())
    check(kernel.cols == 88 and not any(fixed * Matrix(delta)), "Wrong control space")
    signatures = {(): 0}
    transitions = Counter()
    costs = {}

    @cache
    def factors(n):
        return tuple((int(k), int(v)) for k, v in factorint(n).items())

    @cache
    def history(group):
        return [local_history(word, slots, group) for word in words]

    @cache
    def price(group, labels):
        counts = Counter()
        for code, bank in zip(labels, history(group), strict=True):
            for h, p in bank.items():
                counts[code, h] += p
        check(sum(counts.values()) == 132, "Incomplete aperture")
        powers = {}
        for i, (code, bank) in enumerate(zip(labels, history(group), strict=True)):
            for h, p in bank.items():
                n = counts[code, h]
                for sign, weight in ((-1, n.numerator), (1, n.denominator)):
                    for k, e in factors(weight):
                        powers.setdefault(k, [Q()] * len(words))[i] += sign * p * e
        coefficients, signature = [], []
        for prime, values in sorted(powers.items()):
            terms = Matrix([values]) * kernel
            if any(terms):
                signature.append((prime, tuple(terms)))
            used = sum(x*y for x, y in zip(delta, values, strict=True))
            if used:
                coefficients.append((str(prime), str(used)))
        key = tuple(signature)
        code = signatures.setdefault(key, len(signatures))
        costs[code] = list(powers.values())
        return tuple(coefficients), code

    @cache
    def partition(setting, sites):
        tree, donors = fields[setting]
        edges = sorted({tuple(sorted((u, v))) for u in sites for v in at(u)})
        # Only the equality partition of the electric labels affects entropy.
        labels = {}
        def code(q):
            tag = initial_field(q, roles, donors, tree, sites, edges)
            return labels.setdefault(tag, len(labels))
        codes = {q: code(q) for q in sorted(set(charges))}
        return tuple(codes[q] for q in charges)

    # A ball with no source owner records only a function of the fixed electric
    # class. This allows an exhaustive search up to the named stopping depth.
    centres = set().union(*(depths(u, at, stop) for u in roles))
    radii = []
    for r in range(stop + 1):
        results = [Counter() for _ in range(4)]
        changes = []
        both, covered = 0, 0
        for centre in sorted(centres):
            ball = set(depths(centre, at, r))
            group = tuple(i for i, a in enumerate(roles) if a in ball)
            if not group:
                continue
            covered += 1
            both += int(2 in group and 5 in group)
            menu = [partition(k, tuple(sorted(ball.intersection(tree))))
                    for k, (tree, _) in enumerate(fields)]
            menu.append((0,) * len(words))
            scores, codes = zip(*(price(group, m) for m in menu), strict=True)
            transitions[codes] += 1
            for counter, score in zip(results, scores, strict=True):
                counter[score] += 1
            if any(scores):
                changes.append(dict(home=centre, source_roles=group, ball_size=len(ball),
                                    coefficients=[dict(d) for d in scores]))
        radii.append(dict(hops=r, intersecting=covered, both_guards=both,
                          nonzero=[covered - c[()] for c in results], responses=changes))
    # If the price of each aperture is invariant across the three full
    # compensating preparations, every edge here forces equality of two
    # prices on that tangent. A connection to 0 forces zero.
    zero = {0}
    for _ in signatures:
        for codes in transitions:
            if zero.intersection(codes[:3]):
                zero.update(codes[:3])
    remaining = sorted(set(signatures.values()) - zero)
    load_squared = Matrix([[(load(w[2]) - load(w[5])) ** 2 for w in words]])
    joined_price = ((2, tuple(load_squared * kernel / 2)),)
    check(remaining == [7] and signatures[joined_price] == 7
          and transitions[(7, 7, 7, 7)] == 2 and sum(transitions.values()) == 176
          and transitions[(0, 0, 0, 0)] == 134,
          "Field-independent response differs from the joined price")
    # For rational changes the logarithms of distinct primes are independent
    # over Q by unique factorization. Enforce every vanishing coefficient.
    fixed_all = Matrix.vstack(fixed, *(Matrix(costs[k]) for k in zero if costs[k]))
    design = Matrix.hstack(*fixed_all.T.columnspace())
    inverse = (design.T * design).inv() * design.T
    def remove(v):
        return v - design * (inverse * v)
    residual = remove(load_squared.T / 2)
    adjusted = remove(Matrix(delta))
    guard = [(w[2], w[5]) for w in words]
    sector = centred(guard, charges, load_squared.T) / 2
    check(design.cols == 57 and residual == sector and any(residual)
          and not any(fixed_all * adjusted) and any(adjusted)
          and not any(load_squared * adjusted), "Invariant projection differs")
    invariant = dict(rational_directions=len(words) - design.cols,
                     archive_contrast={str(k): v for k, v in sorted(Counter(adjusted).items())},
                     archive_response_bits=str((load_squared * adjusted)[0] / 2),
                     aligned=[dict(stocks=w, price_bits=str(d))
                              for w, d in zip(words, residual, strict=True) if d])
    return dict(settings=["ascending_root", "descending_root", "via_first_partner",
                          "withhold_initial_field"],
                donors=[donors for _, donors in fields],
                coefficient_units="natural logarithm of prime per unit of t",
                ordinary_tangent_dimension=kernel.cols,
                preparation_invariant=invariant,
                classes=[dict(price_ids=ids, windows=n) for ids, n in sorted(transitions.items())],
                forced_zero_if_equal=sorted(zero), possible_nonzero_if_equal=remaining,
                translated_windows=radii)


def run(archive):
    panel = windows(archive, 3000)
    check(panel == windows(archive, 7904), "Cuts disagree on a translated observation")
    return dict(reference="receipt.json", manifest_sha256={
        f"level202-r{k}": sphere.MANIFESTS[f"level202-r{k}"] for k in (3000, 7904)},
        **panel)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path, default=sphere.DEFAULT)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    result = json.dumps(run(args.archive), indent=2) + "\n"
    if args.verify:
        check(result == (HERE / "translations.json").read_text(), "Window result differs")
        print("Verified translated apertures on both cuts")
    else:
        print(result, end="")
