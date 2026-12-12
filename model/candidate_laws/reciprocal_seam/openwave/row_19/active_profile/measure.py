"""Infer the omitted first variation from a separate joined-load measurement."""

import argparse
from collections import Counter
from fractions import Fraction as Q
from functools import cache
from itertools import product
import json
from pathlib import Path

import numpy as np
from sympy import Matrix

from .... import RELEASE
from ....electric import CHARGE_THIRDS
from ...experiments.modular_shell_response.guards import (
    compensation_tree, electric_trace, indicator,
)
from ...experiments.shared_source_closure.native_aperture import (
    depths, initial_field, local_history,
)
from ...row_26.four_routes.guards import census, coarse_rule, load
from ...row_26.guard_reconstruction import sphere_transfer as sphere
from ...row_26.guard_reconstruction.work import (
    KAPPA, REFINEMENTS, meters, resident_spectrum,
)

HERE = Path(__file__).resolve().parent


def check(ok, why):
    if not ok:
        raise ValueError(why)


def histogram(values):
    return {str(k): v for k, v in sorted(Counter(values).items())}


def archived(row, roles):
    book = sphere.booking(roles)
    readings = []
    for a, b in (book[2], book[4]):
        observed = []
        for u, v in ((a, b), (b, a)):
            neighbours, record = row(u)
            observed.append(int(record[4 + neighbours.index(v)]) >> 4)
        check(observed[0] == observed[1], "Birth reports differ")
        readings.append(observed[0] == 1)
    return {
        "initial_loads_in_role_order": [int(row(a)[1][0]) for a in roles],
        "two_births": all(readings),
    }


def sharp_charges(archive, name, roles):
    folder = archive / name
    m = json.loads((folder / "manifest.json").read_bytes())
    n = m["owners"]
    electric = folder / "material/electric.i8"
    check(m["release"] == RELEASE and electric.stat().st_size == 8 * n
          and m["files"][f"{name}/material/electric.i8"]["sha256"] == m["electric_sha256"],
          "Wrong sharp preparation")
    keys = np.memmap(folder / "material/keys.u64", "<u8", "r", shape=(n,))
    field = np.memmap(electric, "i1", "r", shape=(n, 8))
    ids = np.searchsorted(keys, np.array(roles, dtype="<u8"))
    check(tuple(keys[ids]) == roles, "Missing charge owner")
    return list(map(int, field[ids, 5]))


def apertures(row, at, placements):
    # A two-hop receiver must retain both guards and exclude both first
    # emitters. Take the least numbered home if several qualify.
    chosen, recorded = [], []
    for roles in placements:
        a, b = roles[2], roles[5]
        homes = depths(a, at, 2).keys() & depths(b, at, 2).keys()
        eligible = []
        for home in sorted(homes):
            ball = set(depths(home, at, 2))
            if not ball.intersection(roles[:2]):
                eligible.append(home)
        recorded.append(dict(owners=roles, homes=eligible, **archived(row, roles)))
        if eligible:
            home = eligible[0]
            support = set(roles) | set(depths(home, at, 2))
            support |= {v for u in support for v in at(u)}
            chosen.append((roles, home, support))
    return chosen, recorded


def price(histories):
    # Express every information price relative to the largest bin.
    counts = Counter()
    for law in histories:
        for h, p in law.items():
            counts[h] += p
    prices = []
    for law in histories:
        ratios = {max(counts.values()) / counts[h] for h in law}
        check(len(ratios) == 1 and ratios <= {1, 2, 4}, "Price depends on the Born branch")
        prices.append({1: 0, 2: 1, 4: 2}[ratios.pop()])
    return Matrix(prices), histogram(counts.values())


@cache
def controls(words, tags):
    # Remove the complete ordinary stock prices and all electric class
    # prices, without consulting the entropy or the joined instrument.
    separate = [indicator(v) for v in zip(*words, strict=True)]
    design = Matrix.vstack(indicator(tags), *separate)
    basis = Matrix.hstack(*design.T.columnspace())
    return basis, (basis.T * basis).inv() * basis.T


def centred(words, tags, costs):
    sums, counts = Counter(), Counter()
    for (a, b), c, k in zip(words, tags, costs, strict=True):
        for pair in ((a, None), (None, b), (None, None)):
            sums[c, pair] += k
            counts[c, pair] += 1

    def mean(c, a=None, b=None):
        return sums[c, (a, b)] / counts[c, (a, b)]

    return Matrix([
        k - mean(c, a=a) - mean(c, b=b) + mean(c)
        for (a, b), c, k in zip(words, tags, costs, strict=True)
    ])


def acquire(at, roles, home, forbidden, observed=None):
    check(sphere.is_source(roles, at), "Predecessor book differs")
    schedule = sphere.booking(roles)
    book, allowed = census(schedule, [schedule[2], schedule[4]], coarse_rule())
    slots = [(roles.index(a), roles.index(b)) for a, b in schedule]
    incident = {tuple(sorted((u, v))) for u in roles for v in at(u)}
    tree, donors = compensation_tree(lambda u: set(at(u)) - forbidden, sorted(roles), incident)
    ball = set(depths(home, at, 2))
    edges = sorted({tuple(sorted((a, b))) for a in ball for b in at(a)})
    inside = [i for i, a in enumerate(roles) if a in ball]
    check(2 in inside and 5 in inside and not {0, 1}.intersection(inside),
          "Receiver sees the wrong services")
    words, tags, histories, revealed = [], [], [], []
    separate, joined, odd = [], [], []
    electric = {}
    bonds = schedule + sorted(incident - {tuple(sorted(b)) for b in schedule})
    for opening, (signs, _) in allowed.items():
        levels = [opening[book["owners"].index(a)] for a in roles]
        for word in product(*(REFINEMENTS[v] for v in levels)):
            charges = tuple(CHARGE_THIRDS[v] for v in word)
            tag = (charges, signs)
            trace = electric_trace(word, slots, slots[0])
            check(electric.setdefault(tag, trace) == trace, "Electric histories differ")
            words.append(word)
            tags.append(tag)
            # The same Gauss solution on every replica in this electric class.
            gauss = initial_field(charges, roles, donors, tree, ball, edges)
            law = local_history(word, slots, inside)
            histories.append({(gauss, h): p for h, p in law.items()})
            revealed.append({(gauss, h, signs): p for h, p in law.items()})
            settings = dict(schedule=schedule, refinements=tuple((x,) for x in word))
            stock_ids = tuple(range(6))
            pre = resident_spectrum(stock_ids, roles, bonds, **settings)
            separate.append([p for seam in pre for p in seam])
            post = resident_spectrum(stock_ids, roles, schedule,
                                     exchanges=(schedule[0],), **settings)
            contrast, parity = meters(post[1], 1)
            joined.append(contrast)
            odd.append(parity)
    # Sort in role order so that independent placements can share the basis.
    order = sorted(range(len(words)), key=words.__getitem__)
    words, tags, histories, revealed, separate, joined, odd = [
        [items[k] for k in order]
        for items in (words, tags, histories, revealed, separate, joined, odd)
    ]
    guard = [(w[2], w[5]) for w in words]
    total = len(words)
    check(total == book["both_birth_weight"] == 132, "Opening census differs")
    e1 = Matrix([(load(x) - 1) ** 2 for x, _ in guard])
    e2 = Matrix([(load(y) - 1) ** 2 for _, y in guard])
    charge, counts = price(histories)
    full, complete_counts = price(revealed)
    contact = Matrix(joined)
    check(contact == Matrix([(load(x) - load(y)) ** 2 for x, y in guard]),
          "Joined meter disagrees with guard loads")
    extra = int(3 not in inside and 4 not in inside)
    check(2 * charge == e1 + e2 + contact + 2 * extra * e1,
          "Independent information prediction failed")
    # Every control is a possible additive price in the observer comparison.
    basis, inverse = controls(tuple(words), tuple(tags))
    def remove(y):
        return y - basis * (inverse * y)
    residual = remove(contact) / 2
    check(remove(charge) == residual and remove(full).is_zero_matrix,
          "Conditional price identity failed")
    check(remove(Matrix(separate)).is_zero_matrix, "Separate meter distinguishes residual")
    check((basis.T * residual).is_zero_matrix, "Incorrect least-squares projection")
    sector = centred(guard, tags, contact) / 2
    check(centred(guard, tags, charge) == sector,
          "Class-conditioned variation differs")
    # Explicitly test full within-class row and column balance.
    for index in (0, 1):
        categories = [(c, pair[index]) for c, pair in zip(tags, guard, strict=True)]
        check((indicator(categories) * sector).is_zero_matrix, "Marginal price changed")
    energy = KAPPA * contact + Matrix(odd)
    same_load = Matrix([int(load(x) == load(y) and x != y) for x, y in guard])
    check(energy - same_load / 2 == 17 * contact / 2,
          "Joined energy has another contribution")
    check(residual.dot(residual) / total == Q(41, 4356)
          and sector.dot(sector) / total == Q(1, 264),
          "Independent-source variance changed")
    result = dict(owners=roles, home=home, ball=sorted(ball), donors=donors,
                  inside_roles=inside, source_openings=total, all_openings=book["total"],
                  electric_classes=len(electric), ordinary_price_rank=basis.cols,
                  pre_contact_meter_probabilities=len(separate[0]),
                  local_histories_by_weight=counts, both_signs_revealed=complete_counts,
                  extra_first_guard_price=extra, joined_load=histogram(joined),
                  ordinary_residual=histogram(residual), sector_residual=histogram(sector))
    if observed is not None:
        hits = [i for i, w in enumerate(words)
                if list(map(load, w)) == observed["initial_loads_in_role_order"]
                and list(tags[i][0]) == observed["initial_charges_in_role_order"]]
        check(hits and observed["two_births"], "Archived opening outside the assay")
        result["archived"] = dict(**observed, compatible_colours=len(hits),
                                  ordinary=histogram(residual[i] for i in hits),
                                  sector=histogram(sector[i] for i in hits))
        # The source direction uses the recorded opening and the ordinary
        # prices alone. Keep the unobserved colours at their reference odds.
        empirical = Matrix([int(i in hits) for i in range(total)]) / len(hits)
        delta = remove(empirical)
        check((basis.T * delta).is_zero_matrix and (Matrix(separate).T * delta).is_zero_matrix,
              "A separate price resolves the change")
        check(not any(centred(guard, tags, empirical)), "Sector test resolves the tag")
        limit = 1 / (total * max(abs(d) for d in delta))
        response = []
        for arm in (-1, 0, 1):
            p = Matrix.ones(total, 1) / total + arm * limit * delta
            check(min(p) >= 0 and sum(p) == 1, "Nonphysical probability arm")
            response.append(dict(arm=arm, prices=histogram(p),
                                 mean_relative_price_bits=str(p.dot(charge)),
                                 mean_load_contrast=str(p.dot(contact)),
                                 mean_odd_exchange=str(p.dot(Matrix(odd))),
                                 mean_contact_energy=str(p.dot(energy))))
        check(limit == Q(1, 16) and delta.dot(charge) == delta.dot(contact) / 2 == Q(1, 22)
              and not delta.dot(full) and delta.dot(energy) == Q(31, 44),
              "Archive-selected response differs")
        result["archive_conditioned_assay"] = dict(
            direction_counts=histogram(delta), maximum_symmetric_exposure=str(limit),
            derivative_bits=str(delta.dot(charge)),
            derivative_joined_energy=str(delta.dot(energy)),
            derivative_equal_load_different_stocks=str(delta.dot(same_load)),
            derivative_at_full_exposure_bits=str(limit * delta.dot(charge)),
            arms=response,
        )
    # The response and energy are measured independently of both projections.
    symbols = [(Q(d), Q(k), Q(r), Q(s), Q(e)) for d, k, r, s, e in
               zip(charge, contact, residual, sector, energy, strict=True)]
    return result, set(tree), symbols


def composition(panels):
    """Compare independent contacts on a fixed meter, a fair bit and repeated reports."""
    counts = Counter({(Q(),) * 5: 1})
    report = []
    for n, records in enumerate(panels, 1):
        update = Counter()
        panel = Counter(records)
        for v, a in counts.items():
            for w, b in panel.items():
                update[tuple(x + y for x, y in zip(v, w, strict=True))] += a * b
        counts = update
        total = sum(counts.values())
        check(total == 132**n, "Independent product incomplete")

        def mean(f):
            return sum(m * f(*v) for v, m in counts.items()) / total

        ordinary = mean(lambda d, k, r, s, e: r * r)
        sector = mean(lambda d, k, r, s, e: s * s)
        check(ordinary == mean(lambda d, k, r, s, e: d * r) == Q(41 * n, 4356)
              and sector == mean(lambda d, k, r, s, e: d * s) == Q(n, 264),
              "Variance does not predict the slope")
        # The same one-bit report is available on the joined-load apparatus.
        # Split ties equally. Conditioning on the herald gives p(1 +/- bit).
        def bit(s):
            return int(s > 0) - int(s < 0)

        joint = mean(lambda d, k, r, s, e: d * bit(s))
        check(mean(lambda d, k, r, s, e: bit(s)) == 0
              and joint == mean(lambda d, k, r, s, e: abs(s))
              == mean(lambda d, k, r, s, e: k * bit(s) / 2)
              == mean(lambda d, k, r, s, e: e * bit(s) / 17),
              "Signed energy comparison failed")
        # Product of n local two-arm paths, each scored by 4s. The derivative
        # at the origin adds even though the finite path need not be affine.
        local = mean(lambda d, k, r, s, e: d * 4 * s)
        check(local == Q(n, 66), "Nonadditive local response")
        # Verify that neither one fixed trigger per panel nor a single verdict
        # enforces exact quadrature of the signed slopes.
        if n > 1:
            check(joint**2 != Q(n, 66**2) and local**2 != Q(n, 66**2),
                  "Unexpected signed quadrature")
        report.append(dict(independent_panels=n, openings=total,
                           ordinary_squared_gain_bits=str(ordinary),
                           sector_squared_gain_bits=str(sector),
                           one_bit_slope_bits=str(joint),
                           one_bit_joined_energy=str(17 * joint),
                           one_local_trigger_each_bits=str(local),
                           repeated_one_record_bits=report[0]["one_bit_slope_bits"]
                           if report else str(joint)))
    return report


def run(archive):
    owners, row = sphere.small_rows(archive, "level2")
    at = sphere.services(row)
    choices, releases = apertures(row, at, sphere.find_sources(owners, at))
    check(len(releases) == 5 and len(choices) == 3, "Different two-hop placements")
    used, panels, banks = set(), [], []
    for roles, home, footprint in choices:
        forbidden = used.union(*(p for r, _, p in choices if r != roles))
        check(not footprint & forbidden, "Receiver footprints overlap")
        sample, tree, symbols = acquire(at, roles, home, forbidden)
        check(not tree & forbidden, "Compensating fields overlap")
        used.update(tree, footprint)
        sample["footprint_with_field_tree"] = sorted(tree | footprint)
        panels.append(sample)
        banks.append(symbols)
    reference = None
    manifests = {"level2": sphere.SMALL["level2"]}
    for cut in (3000, 7904):
        name = f"level202-r{cut}"
        row = sphere.mounted_rows(archive, cut)
        manifests[name] = sphere.MANIFESTS[name]
        roles = sphere.TARGET
        observed = archived(row, roles)
        observed["initial_charges_in_role_order"] = sharp_charges(archive, name, roles)
        result, _, _ = acquire(sphere.services(row), roles, roles[4], set(), observed)
        check(reference is None or reference == result, "Reporting cuts differ")
        reference = result
    return dict(release=RELEASE, manifest_sha256=manifests,
                level2_recorded=releases, level2_prepared=panels,
                composition=composition(banks), level202_both_cuts=reference)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path, default=sphere.DEFAULT)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    receipt = json.dumps(run(args.archive), indent=2) + "\n"
    if args.verify:
        check(receipt == (HERE / "receipt.json").read_text(), "Recorded measurements differ")
        print("Verified three disjoint receivers and both Level 202 cuts")
    else:
        print(receipt, end="")
