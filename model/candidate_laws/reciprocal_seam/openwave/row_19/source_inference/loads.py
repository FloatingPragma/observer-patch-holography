"""Identify the entropy slope from the spread of a conserved regional count."""

import argparse
from collections import Counter, defaultdict
from fractions import Fraction as Q
from hashlib import sha256
from itertools import combinations, product
import json
from math import comb
from pathlib import Path

from ....electric import CHARGE_THIRDS, repair_terms, swap_term
from ...experiments.modular_shell_response.guards import electric_trace
from ...experiments.shared_source_closure.native_aperture import local_history
from ...row_26.four_routes.guards import load
from ..active_profile import measure

HERE = Path(__file__).resolve().parent
SLOTS = [(0, 5), (0, 2), (0, 1), (3, 2), (3, 4)]


def check(ok, detail):
    if not ok:
        raise ValueError(detail)


def accepted():
    """Filter by the two real birth reports. Audit all earlier services too."""
    coarse = {}
    for a, b in product(range(7), repeat=2):
        terms = repair_terms(a, b)
        before = load(a), load(b)
        for term in (*terms, swap_term(a, b)):
            check(load(term.left) + load(term.right) == sum(before), "Load leak")
        for term in terms:
            after = load(term.left), load(term.right)
            check(
                coarse.setdefault(before, after) == after,
                "Fine stock alters coarse outcome",
            )
    tally = Counter()
    words = []
    for w in product(range(3), repeat=6):
        q = list(w)
        births = []
        for a, b in SLOTS:
            before = q[a], q[b]
            q[a], q[b] = coarse[before]
            births.append(before != (q[a], q[b]))
        key = (int(births[2]), int(births[4]))
        tally[key] += 5 ** w.count(1)
        if key == (1, 1):
            check(sum(w) == 4 + w[2] + w[5] and sum(q) == sum(w), "Source identity")
            words.extend(product(*(measure.REFINEMENTS[i] for i in w)))
    check(
        sum(tally.values()) == 7**6
        and tally[1, 1] == len(words) == len(set(words)) == 132,
        "Unexpected acceptance",
    )
    return sorted(words), {
        "".join(map(str, key)): n for key, n in sorted(tally.items())
    }


def prices(words, panel):
    """Reconstruct the local history prices without importing the joined-load fit."""
    roles = panel["owners"]
    schedule = [
        (roles.index(a), roles.index(b)) for a, b in measure.sphere.booking(roles)
    ]
    check(schedule == SLOTS, "Wrong booking")
    histories = [local_history(w, schedule, panel["inside_roles"]) for w in words]
    bins = Counter()
    tagged = Counter()
    for w, bank in zip(words, histories, strict=True):
        bins.update(bank)
        c = tuple(CHARGE_THIRDS[v] for v in w)
        for h, p in bank.items():
            tagged[c, h] += p
    check(
        len(set(tagged.values())) == 1
        and measure.histogram(tagged.values()) == panel["both_signs_revealed"],
        "A tagged price has nonzero first variation",
    )
    check(
        measure.histogram(bins.values()) == panel["local_histories_by_weight"],
        "Initial electric readings split the local price",
    )
    result = []
    k = 1 + 2 * panel["extra_first_guard_price"]
    for w, bank in zip(words, histories, strict=True):
        ratios = {max(bins.values()) / bins[h] for h in bank}
        check(len(ratios) == 1 and ratios <= {1, 2, 4}, "Nonbinary price")
        d = {1: 0, 2: 1, 4: 2}[ratios.pop()]
        a, b = load(w[2]) - 1, load(w[5]) - 1
        # This pointwise identity covers every matched perturbation, including
        # those that change individual stock prices within electric classes.
        check(
            2 * d + (sum(map(load, w)) - 6) ** 2 == (k + 2) * a * a + 3 * b * b,
            "Price residual",
        )
        result.append(d)
    return result


def electrical(words):
    traces = {}
    labels = []
    for w in words:
        c = tuple(CHARGE_THIRDS[x] for x in w)
        tape = electric_trace(w, SLOTS, SLOTS[0])
        check(
            traces.setdefault(c, tape) == tape, "Electrical control detects the change"
        )
        labels.append(c)
    check(len(traces) == 36, "Electrical class count")
    return labels


def fair_vote(rows):
    """Return E[vote | word] and a dual bound in one matched group.

    The detector is deliberately sensitive only to four freely varying binary
    guard loads with exactly two high readings. Outside this domain its vote
    is an independent fair coin.
    """
    columns = [sorted(set(col)) for col in zip(*rows, strict=True)]
    free = [i for i, col in enumerate(columns) if len(col) > 1]
    check(
        all(
            col == list(range(col[0], col[-1] + 1)) and len(col) <= 2 for col in columns
        ),
        "Unexpected load alphabet",
    )
    bits = [tuple(v[i] - columns[i][0] for i in free) for v in rows]
    n = sum(bits[0])
    check(all(sum(b) == n for b in bits), "Unmatched total load")
    if len(free) == 4 and n == 2:
        check(len(bits) == len(set(bits)) == 6, "Incomplete six-word sector")
        check(
            columns[0] == columns[1] and columns[2] == columns[3],
            "Unequal pair offsets",
        )
        vote = [Q(1, 2) if b[0] != b[1] else Q(-1) for b in bits]
        check(Counter(vote) == {Q(1, 2): 4, -1: 2}, "Inconsistent sectors")
        return vote, 2
    # With at most one high or one low, every function of the free
    # loads is a sum of single-site indicators on the group.
    check(min(n, len(free) - n) <= 1, "Missing independent load direction")
    return [Q(0)] * len(bits), 0


def paired(words, labels, totals, prices_by_home):
    """Group all ordered pairs before any vote is selected."""
    groups = defaultdict(list)
    for i, j in product(range(len(words)), repeat=2):
        groups[labels[i], labels[j], totals[i] + totals[j]].append((i, j))
    contrasts = {}
    support = []
    cap = 0
    for group, entries in groups.items():
        rows = [tuple(load(words[i][k]) for i in e for k in (2, 5)) for e in entries]
        scores, bound = fair_vote(rows)
        if not bound:
            continue
        cap += bound
        support.append(
            {
                "electric_guard_pairs": [[c[2], c[5]] for c in group[:2]],
                "summed_load": group[2],
                "words": len(rows),
            }
        )
        check(
            sum(scores) == 0 and all(abs(v) <= 1 for v in scores), "Invalid fair split"
        )
        for pos in (0, 1):
            for k in range(6):
                balance = Counter()
                for entry, v in zip(entries, scores, strict=True):
                    balance[words[entry[pos]][k]] += v
                check(not any(balance.values()), "One stock predicts the report")
        contrasts.update(zip(entries, scores, strict=True))
    size = len(words) ** 2

    def change(f):
        return sum(score * f(i, j) for (i, j), score in contrasts.items()) / size

    covariance = change(lambda i, j: (totals[i] - 6) * (totals[j] - 6))
    check(change(lambda i, j: (totals[i] + totals[j] - 12) ** 2) == 0, "Total variance")
    check(covariance == Q(cap, size) == Q(1, 2178), "Missed sharp bound")
    comparisons = []
    for a, b in combinations(prices_by_home, 2):
        d, e = prices_by_home[a], prices_by_home[b]
        first = change(lambda i, j: d[i])
        second = change(lambda i, j: e[j])
        # At the product reference the joint negative log likelihood
        # is the sum of the two negative log likelihoods on every history.
        check(first == second == covariance / 2, "Price and covariance disagree")
        check(
            change(lambda i, j: (totals[i] - 6) ** 2) == -2 * first
            and change(lambda i, j: (totals[j] - 6) ** 2) == -2 * second,
            "Local variances",
        )
        comparisons.append(
            {"homes": [a, b], "local_slopes_bits": [str(first), str(second)]}
        )
    return dict(
        ordered_openings=size,
        matched_groups=len(groups),
        responsive=support,
        conditional_vote_means=measure.histogram(contrasts.values()),
        comparisons=comparisons,
        covariance_slope=str(covariance),
        summed_slope_bits=str(covariance),
        upper_bound_bits=str(Q(cap, size)),
        lower_bound_bits=str(-Q(cap, size)),
        before_report_bits="0",
    )


def majority(m):
    """Linear response to one report made from m independent fair votes."""
    if m < 1:
        raise ValueError("A majority needs at least one comparison")
    return Q(m * comb(m - 1, (m - 1) // 2), 2 ** (m - 1))


def products(one):
    # Joint histogram of the vote sum and summed price relative to the
    # unconditional mean. Each vote's two conditional means are opposite.
    mass = {0: Q(1)}
    price = {0: Q(0)}
    rows = []
    for m in range(1, 66):
        p, d = Counter(), Counter()
        for x in mass:
            for vote in (-1, 1):
                p[x + vote] += mass[x] / 2
                d[x + vote] += (price[x] + vote * one * mass[x]) / 2
        mass, price = p, d
        value = sum((int(x > 0) - int(x < 0)) * v for x, v in price.items())
        check(
            sum(mass.values()) == 1
            and sum(price.values()) == 0
            and value == one * majority(m),
            "Majority formula",
        )
        if m in (1, 2, 3, 4, 9, 16, 64, 65):
            rows.append(
                dict(
                    independent_pairs=m,
                    majority_bits=str(value),
                    minority_bits=str(-value),
                    all_positive_bits=str(m * one),
                    repeated_pair_bits=str(one),
                    unselected_bits="0",
                )
            )
    return rows


def run(archive=None):
    record = (measure.HERE / "receipt.json").read_bytes()
    panels = json.loads(record)
    if archive is not None:
        check(
            (json.dumps(measure.run(archive), indent=2) + "\n").encode() == record,
            "Aperture replay differs",
        )
    words, tally = accepted()
    totals = [sum(map(load, w)) for w in words]
    labels = electrical(words)
    small = panels["level2_prepared"]
    for a, b in combinations(small, 2):
        check(
            set(a["footprint_with_field_tree"]).isdisjoint(
                b["footprint_with_field_tree"]
            ),
            "Two panels share a source or a field tree",
        )
    costs = {p["home"]: prices(words, p) for p in small}
    large = panels["level202_both_cuts"]
    d = prices(words, large)
    # The commissioned positive one-panel comparison. Two equal-charge
    # rectangles vary both guards at fixed separate stocks.
    mark = []
    for w in words:
        pair = w[2], w[5]
        sector = (0, 4) if w[0] == w[3] == 0 else (6, 5) if w[0] == w[3] == 6 else ()
        mark.append(
            (1 if pair[0] != pair[1] else -1) if set(pair) <= set(sector) else 0
        )
    joint = [int(load(w[2]) != 1 and load(w[5]) != 1) for w in words]
    for w, u in zip(words, joint, strict=True):
        e = [(load(w[i]) - 1) ** 2 for i in (2, 5)]
        check((sum(map(load, w)) - 6) ** 2 == sum(e) + 2 * u, "Opposite extremes")
    for col in (labels, *zip(*words, strict=True)):
        matches = Counter()
        for key, v in zip(col, mark, strict=True):
            matches[key] += v
        check(not any(matches.values()), "One-panel matching")
    laws = []
    for sign in (-1, 0, 1):
        hist = Counter()
        for q, v in zip(totals, mark, strict=True):
            hist[q] += 1 + sign * v
        check(
            sum(hist.values()) == 132
            and sum((v - 6) * n for v, n in hist.items()) == 0,
            "Unmatched mean",
        )
        slope = Q(sign * sum(x * y for x, y in zip(mark, d, strict=True)), 132)
        var = Q(sum((v - 6) ** 2 * n for v, n in hist.items()), 132)
        check(
            slope == sign * Q(1, 66) and var == Q(19, 66) - 2 * slope,
            "One-panel control",
        )
        both = Q(sum(u * (1 + sign * v) for u, v in zip(joint, mark, strict=True)), 132)
        check(slope == Q(1, 66) - both, "Extremal reading")
        laws.append(
            dict(
                sign=sign,
                counts=[hist[i] for i in range(4, 9)],
                variance=str(var),
                both_extreme=str(both),
                slope_bits=str(slope),
            )
        )
    pair = paired(words, labels, totals, costs)
    return dict(
        release=panels["release"],
        manifest_sha256=panels["manifest_sha256"],
        aperture_receipt_sha256=sha256(record).hexdigest(),
        single_panel_herald_counts=tally,
        source_owners=large["owners"],
        receiver=large["home"],
        single_panel_loads_4_to_8=laws,
        level2_panels=[{"home": p["home"], "owners": p["owners"]} for p in small],
        level2_two_panel=pair,
        mathematical_products=products(Q(pair["summed_slope_bits"])),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--archive", type=Path, help="Reacquire the cited aperture records"
    )
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    output = json.dumps(run(args.archive), indent=2) + "\n"
    if args.verify:
        check(output == (HERE / "receipt.json").read_text(), "Source receipt differs")
        print("Verified the conserved load comparison and majority bounds")
    else:
        print(output, end="")
