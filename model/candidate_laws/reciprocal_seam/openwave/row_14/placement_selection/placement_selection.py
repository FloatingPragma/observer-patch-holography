"""Row 14: does the row 13 material meter select a charge placement of the neutral three-tag singlet?

The pre-registration is the section of that name in README.md; its SHA-256 is held below.
The energy is the row 13 mean of the commissioned material meter, evaluated through the row 13
census path (binding_occupations.registered_source and binding_bridge.moments) without
modification. The profile reader follows the definitions of charge_profiles in
experiments/tagged_profiles/check.py and must return the filed result on the filed class.
"""

import argparse
from collections import Counter, deque
from fractions import Fraction as F
from functools import cache
from hashlib import sha256
from itertools import combinations, permutations
import json
from pathlib import Path

import numpy as np

from model.executable_model.carrier import CELL_SEAMS
from ....electric import CHARGE_THIRDS, swap_term
from ...receipts import matches
from ...row_13 import binding_bridge as bridge
from ...row_13 import binding_occupations as census
from ...row_13 import tagged_composites as tags


HERE = Path(__file__).resolve().parent
OPENWAVE = HERE.parents[1]
OUT = HERE / "placement-selection.json"
README = HERE / "README.md"
PREREGISTRATION_SHA256 = "b32189fd8d5b903f67381e4e0196062d40cd5b1326c54a6fc0b89d044987edb4"
RELEASE = "20261203-electric-seams-v1"
INPUTS = {
    "release_manifest": tags.MANIFEST,
    "chamber": tags.SOURCE,
    "tagged_composites": OPENWAVE / "row_13/tagged-composites.json",
    "native_columns": OPENWAVE / "row_13/ldc-binding-bridge.json",
    "filed_profile": OPENWAVE / "experiments/tagged_profiles/result.json",
}
KAPPAS = (0, 1, 2, 4, 8, 16, 32)
FILED_KAPPA = tags.KAPPA
PLANT = 1000
SECTOR_TOLERANCE = 1e-9
BASE = tags.HOME_BASE
FILED_PAIRS = tuple(sorted(tags.PAIRS))
FILED_WEAK = tuple(sorted((tags.WEAK_B, tags.WEAK_C)))
# The eight occupied ports and the 28 placements of check.py: combinations(sorted(COLOURS | WEAK), 2).
OCCUPIED = tuple(sorted({p for pair in tags.PAIRS for p in pair} | set(FILED_WEAK)))
CHARGED_WEAK = (tags.WEAK_C,)
CHARGED_OCCUPIED = tuple(sorted({p for pair in tags.PAIRS for p in pair} | set(CHARGED_WEAK)))
DEFINITE = {"positive", "negative"}


def require(condition, message):
    if not condition:
        raise ValueError(message)


# Cited files that moved after the pre-registration was written: the current link and the link as written.
MOVED_LINKS = {
    "../submission_preparation/archived_packet/headline.py": "../../../../../../openwave/14/headline.py",
}


def preregistration_sha256():
    text = README.read_text(encoding="utf-8")
    for current, written in MOVED_LINKS.items():
        text = text.replace(f"]({current})", f"]({written})")
    body = text.split("## Pre-registration\n", 1)[1]
    return sha256(body.split("\n## ", 1)[0].strip().encode()).hexdigest()


def ranges():
    """Least number of seams between two ports of the twelve-port cell."""
    adjacent = {p: set() for p in range(12)}
    for a, b in CELL_SEAMS:
        adjacent[a].add(b)
        adjacent[b].add(a)
    table = {}
    for start in range(12):
        seen = {start: 0}
        queue = deque([start])
        while queue:
            here = queue.popleft()
            for there in adjacent[here]:
                if there not in seen:
                    seen[there] = seen[here] + 1
                    queue.append(there)
        table[start] = seen
    require(max(max(d.values()) for d in table.values()) == 3, "The cell has a different diameter")
    return table


def matchings(occupied, weak):
    colour = tuple(p for p in occupied if p not in weak)
    found = [tuple(m) for m in census.matchings(colour)]
    require(len(found) == 15, "A matching of the six colour ports is missing")
    return found


def classes(occupied, weak_count):
    """Every placement of the lower weak stocks with every matching: {weak: [(pairs, source)]}."""
    return {
        weak: [(pairs, census.registered_source(pairs, weak)) for pairs in matchings(occupied, weak)]
        for weak in combinations(occupied, weak_count)
    }


@cache
def context():
    """Chamber of the row 13 record, compiled native exchange columns, cell ranges and the 420 classes."""
    owners, edges, _ = tags.chamber()
    native = json.loads(INPUTS["native_columns"].read_text())
    exchange = {(r["left"], r["right"]): r["terms"] for r in native["columns"]["exchange"]}
    table = classes(OCCUPIED, 2)
    require(len(table) == 28 and sum(map(len, table.values())) == 420, "Different enumeration of placements")
    return owners, edges, exchange, ranges(), table


def mean_energy(source, edges, exchange, kappa):
    """The row 13 mean of the material meter: first return value of binding_bridge.moments."""
    return bridge.moments(source, edges, exchange, kappa)[0]


@cache
def native_swap(left, right):
    return swap_term(left, right)


def seam_means(source, edges, kappa):
    """Mean of each seam term of the meter, as charge_profiles.read computes it at coupling 8."""
    words = {stocks: amplitude for (stocks, _), amplitude in source.items()}
    norm = sum(a * a for a in words.values())
    first = next(iter(words))
    means = []
    for a, b in edges:
        if not (first[a] or first[b]):
            means.append(F(0))
            continue
        overlap = 0
        for word, amplitude in words.items():
            term = native_swap(word[a], word[b])
            if term.flux == 0:
                swapped = list(word)
                swapped[a], swapped[b] = term.left, term.right
                overlap += amplitude * words.get(tuple(swapped), 0) * int(term.amplitude)
        means.append(kappa * ((first[a] != 0) != (first[b] != 0)) + F(norm - overlap, 2 * norm))
    return means


def contact_weights(source, edges, kappa):
    """Half the mean meter energy of every seam at each home port, gateway seams included."""
    means = seam_means(source, edges, kappa)
    weight = {p: F(0) for p in range(12)}
    for (a, b), value in zip(edges, means, strict=True):
        for end in (a, b):
            if BASE <= end < BASE + 12:
                weight[end - BASE] += value / 2
    return weight, means


def minimizing_centres(weight, dist):
    cost = {i: sum(w * dist[i][p] ** 2 for p, w in weight.items()) for i in range(12)}
    least = min(cost.values())
    return [i for i in range(12) if cost[i] == least]


def port_stocks(source):
    first = next(iter(source))[0]
    return [p for p in range(12) if first[BASE + p]]


def port_charges(source):
    """Table charge of each occupied home port, read from the stock labels of every word."""
    charges = {}
    for p in port_stocks(source):
        values = {CHARGE_THIRDS[stocks[BASE + p]] for stocks, _ in source}
        require(len(values) == 1, "A port holds stocks of different charge")
        charges[p] = values.pop()
    return charges


def load_centres(source, dist):
    return minimizing_centres({p: 1 for p in port_stocks(source)}, dist)


def has_interior_root(c0, c1, c2):
    """Whether c0 + c1 x + c2 x^2 vanishes at some x with 0 < x < 1, for integer coefficients."""
    if c2 == 0:
        return c1 != 0 and 0 < F(-c0, c1) < 1
    at_zero, at_one = c0, c0 + c1 + c2
    if at_zero * at_one < 0:
        return True
    if at_zero == 0:
        return 0 < F(-c1, c2) < 1
    if at_one == 0:
        return 0 < F(c0, c2) < 1
    return c1 * c1 - 4 * c0 * c2 >= 0 and 0 < F(-c1, 2 * c2) < 1 and at_zero * c2 > 0


def interval_sign(c0, c1, c2):
    """Sign of c0 + c1 x + c2 x^2 on the whole open interval (0, 1)."""
    if (c0, c1, c2) == (0, 0, 0) or has_interior_root(c0, c1, c2):
        return "indefinite"
    return "positive" if 4 * c0 + 2 * c1 + c2 > 0 else "negative"


def sign_of(value):
    return "positive" if value > 0 else "negative" if value < 0 else "zero"


def read_centre(centre, charges, dist):
    """Shell charges, signed second moment and sign of the mean inner charge about one centre."""
    shell = [0, 0, 0, 0]
    for port, charge in charges.items():
        shell[dist[centre][port]] += charge
    require(sum(shell) == 0, "The profile reader needs a neutral total")
    moment = F(sum(r * r * q for r, q in enumerate(shell)), 3)
    # sum_r q_r x^r = (1 - x)(E_0 + E_1 x + E_2 x^2) with E_r the charge enclosed to range r.
    enclosed = [sum(shell[: r + 1]) for r in range(3)]
    return {
        "shell_thirds": shell,
        "second_moment_e_range_squared": str(moment),
        "moment_sign": sign_of(moment),
        "enclosed_thirds_to_range_0_1_2": enclosed,
        "inner_charge_sign": interval_sign(*enclosed),
    }


def sign_condition(readings):
    """One common definite sign of the second moment and one of the mean inner charge."""
    moments = {r["moment_sign"] for r in readings}
    inner = {r["inner_charge_sign"] for r in readings}
    return len(moments) == 1 and moments <= DEFINITE and len(inner) == 1 and inner <= DEFINITE


def snapshot(source, edges, exchange, dist, kappa):
    """Every reading of one class at one coupling."""
    weight, means = contact_weights(source, edges, kappa)
    energy = mean_energy(source, edges, exchange, kappa)
    require(sum(means) == energy, "The seam means do not sum to the row 13 mean")
    charges = port_charges(source)
    load = load_centres(source, dist)
    contact = minimizing_centres(weight, dist)
    return {
        "mean": str(energy),
        "seam_means": [str(v) for v in means],
        "load_centres": load,
        "contact_centres": contact,
        "readings": {str(c): read_centre(c, charges, dist) for c in sorted(set(load + contact))},
    }


def check_filed_class():
    """Item 3: the reader returns the filed result on the filed class before any other class is read."""
    _, edges, exchange, dist, _ = context()
    deposit = json.loads(INPUTS["tagged_composites"].read_text())
    filed = json.loads(INPUTS["filed_profile"].read_text())["profile"]
    source = census.registered_source(FILED_PAIRS, FILED_WEAK)
    shot = snapshot(source, edges, exchange, dist, FILED_KAPPA)
    require(
        shot["mean"] == deposit["udd"]["source_mean"] == str(tags.moments(edges, (tags.WEAK_C, tags.WEAK_B))[0]),
        "The census path differs from the filed mean",
    )
    require(deposit["udd"]["weak_local_ports"] == [tags.WEAK_C, tags.WEAK_B], "Different filed placement")
    for station in ("source", "receiver"):
        for rule, centres in (("load", shot["load_centres"]), ("contact", shot["contact_centres"])):
            require(filed[station][rule]["centres"] == centres, f"Different filed {rule} centres")
            require(
                filed[station][rule]["shell_thirds_by_centre"]
                == [shot["readings"][str(c)]["shell_thirds"] for c in centres],
                f"Different filed {rule} shells",
            )
    return {
        "pairs": [list(p) for p in FILED_PAIRS],
        "lower_weak_ports": list(FILED_WEAK),
        "mean": shot["mean"],
        "load_centres": shot["load_centres"],
        "contact_centres": shot["contact_centres"],
        "readings": shot["readings"],
        "equals_filed_result_at_both_stations": True,
    }


def counts(values):
    return dict(sorted(Counter(values).items()))


def by_rule(rows):
    """Signs under each centre rule separately. Outside the criterion of item 4."""
    out = {}
    for c in rows[0]["load_centres"]:
        out[f"load_centre_{c}"] = {
            "moment_sign_counts": counts(row["readings"][c]["moment_sign"] for row in rows),
            "inner_charge_sign_counts": counts(row["readings"][c]["inner_charge_sign"] for row in rows),
        }
    out["load_rule_averaged_over_tied_centres"] = {
        "moment_sign_counts": counts(sign_of(row["mean_load_moment"]) for row in rows),
    }
    contact = [[row["readings"][c] for c in row["contact_centres"]] for row in rows]
    out["contact_energy_rule"] = {
        "moment_sign_counts_over_placement_and_centre": counts(r["moment_sign"] for rs in contact for r in rs),
        "inner_charge_sign_counts_over_placement_and_centre": counts(r["inner_charge_sign"] for rs in contact for r in rs),
        "placements_with_negative_moment_and_positive_inner_charge_at_every_centre": sum(
            all((r["moment_sign"], r["inner_charge_sign"]) == ("negative", "positive") for r in rs) for rs in contact
        ),
        "placements_with_positive_moment_and_negative_inner_charge_at_every_centre": sum(
            all((r["moment_sign"], r["inner_charge_sign"]) == ("positive", "negative") for r in rs) for rs in contact
        ),
        "placements": len(rows),
    }
    return out


def assess(rows):
    """Item 4 on a candidate minimizing set of placements."""
    readings = [r for row in rows for r in row["readings"].values()]
    return {
        "moment_signs": sorted({r["moment_sign"] for r in readings}),
        "inner_charge_signs": sorted({r["inner_charge_sign"] for r in readings}),
        "placements_meeting_the_sign_condition_alone": sum(row["sign_condition_alone"] for row in rows),
        "sign_condition": sign_condition(readings),
    }


@cache
def evaluated(kappa):
    """Items 2 and 3 at one coupling: class means and one row of readings per placement."""
    _, edges, exchange, dist, table = context()
    means, rows = {}, []
    for weak, entries in table.items():
        scored = [(mean_energy(source, edges, exchange, kappa), pairs, source) for pairs, source in entries]
        means.update({(weak, pairs): mean for mean, pairs, _ in scored})
        least = min(mean for mean, _, _ in scored)
        charges = port_charges(entries[0][1])
        load = load_centres(entries[0][1], dist)
        minimizing = []
        for mean, pairs, source in scored:
            if mean != least:
                continue
            weight, seams = contact_weights(source, edges, kappa)
            require(sum(seams) == mean, "The seam means do not sum to the row 13 mean")
            minimizing.append((pairs, minimizing_centres(weight, dist)))
        contact = sorted({c for _, centres in minimizing for c in centres})
        readings = {c: read_centre(c, charges, dist) for c in sorted(set(load) | set(contact))}
        rows.append({
            "lower_weak_ports": list(weak),
            "energy": least,
            "minimizing_matchings": minimizing,
            "load_centres": load,
            "contact_centres": contact,
            "readings": readings,
            "mean_load_moment": sum(F(readings[c]["second_moment_e_range_squared"]) for c in load) / len(load),
            "sign_condition_alone": sign_condition(list(readings.values())),
        })
    require(len({tuple(row["load_centres"]) for row in rows}) == 1, "The load centres depend on the placement")
    return means, rows


def verdict(kappa):
    """Item 4 at one coupling."""
    means, rows = evaluated(kappa)
    levels = sorted({row["energy"] for row in rows})
    selected = [row for row in rows if row["energy"] == levels[0]]
    found = assess(selected)
    gap = levels[1] - levels[0] if len(levels) > 1 else F(0)
    reasons = []
    if len(levels) == 1:
        reasons.append("all 28 energies are equal")
    if DEFINITE <= set(found["moment_signs"]) or DEFINITE <= set(found["inner_charge_signs"]):
        reasons.append("the minimizing set contains both signs")
    if any(len({r["moment_sign"] for r in row["readings"].values()}) > 1
           or len({r["inner_charge_sign"] for r in row["readings"].values()}) > 1 for row in selected):
        reasons.append("a placement of the minimizing set changes sign between centres")
    if "zero" in found["moment_signs"]:
        reasons.append("a placement of the minimizing set reads a zero moment")
    if "indefinite" in found["inner_charge_signs"]:
        reasons.append("a placement of the minimizing set reads an indefinite inner charge")
    passed = gap > 0 and found["sign_condition"]
    require(passed == (not reasons), "The verdict and its reasons disagree")
    return {
        "class_energy_levels": {str(m): n for m, n in sorted(Counter(means.values()).items())},
        "placement_energy_levels": {
            str(level): [row["lower_weak_ports"] for row in rows if row["energy"] == level] for level in levels
        },
        "minimizing_set": [row["lower_weak_ports"] for row in selected],
        "gap_to_next_level": str(gap),
        **found,
        "verdict": "pass" if passed else "fail",
        "fail_reasons": reasons,
        "placements_meeting_the_sign_condition_alone_of_28": sum(row["sign_condition_alone"] for row in rows),
        "by_rule_on_the_minimizing_set": by_rule(selected),
        "by_rule_on_all_28_placements": by_rule(rows),
        "placements": [
            {
                "lower_weak_ports": row["lower_weak_ports"],
                "energy": str(row["energy"]),
                "minimizing_matchings": [[list(p) for p in pairs] for pairs, _ in row["minimizing_matchings"]],
                "contact_centres_by_matching": [centres for _, centres in row["minimizing_matchings"]],
                "sign_condition_alone": row["sign_condition_alone"],
            }
            for row in rows
        ],
    }


def planted_control(rows, coefficient):
    """Item 6a: add coefficient times the load-rule moment, averaged over the tied load centres."""
    values = sorted({row["mean_load_moment"] for row in rows})
    step = min(b - a for a, b in zip(values, values[1:]))
    spread = max(row["energy"] for row in rows) - min(row["energy"] for row in rows)
    require(abs(coefficient) * step > spread, "The planted term does not dominate")
    planted = {tuple(row["lower_weak_ports"]): row["energy"] + coefficient * row["mean_load_moment"] for row in rows}
    least = min(planted.values())
    selected = [row for row in rows if planted[tuple(row["lower_weak_ports"])] == least]
    signs = sorted({sign_of(row["mean_load_moment"]) for row in selected})
    wanted = "negative" if coefficient > 0 else "positive"
    return {
        "coefficient_exchange_units_per_e_range_squared": coefficient,
        "smallest_step_of_the_averaged_moment": str(step),
        "spread_of_unplanted_energies": str(spread),
        "minimizing_set": [row["lower_weak_ports"] for row in selected],
        "averaged_load_moments_on_the_set": sorted({str(row["mean_load_moment"]) for row in selected}, key=F),
        "averaged_moment_signs_on_the_set": signs,
        "follows_the_planted_term": signs == [wanted],
        "item_4_on_the_set": assess(selected),
    }


def relabel(source, mapping):
    return {(tuple(mapping.get(s, s) for s in stocks), field): amplitude for (stocks, field), amplitude in source.items()}


def relabelling_control(kappa=FILED_KAPPA):
    """Item 6b: the six permutations of the colour labels on all words of all classes."""
    _, edges, exchange, dist, table = context()
    checked = 0
    for entries in table.values():
        for _, source in entries:
            reference = snapshot(source, edges, exchange, dist, kappa)
            for order in permutations((1, 2, 3)):
                moved = relabel(source, dict(zip((1, 2, 3), order, strict=True)))
                # The identity returns the same words, whose snapshot is the reference.
                require(moved == source or snapshot(moved, edges, exchange, dist, kappa) == reference,
                        "A colour relabelling changed a reading")
                checked += 1
    return {
        "coupling": kappa,
        "classes": sum(map(len, table.values())),
        "permutations_per_class": 6,
        "relabelled_snapshots_equal_to_the_original": checked,
        "compared": "mean, all 92 seam means, load and contact-energy centres, shells and signs",
    }


def position(value, values):
    levels = sorted(set(values))
    return {
        "mean": str(value),
        "level_from_the_minimum": levels.index(value),
        "levels": len(levels),
        "strictly_lower": sum(v < value for v in values),
        "equal_including_itself": sum(v == value for v in values),
        "of": len(values),
    }


def filed_position(kappa=FILED_KAPPA):
    """Item 6c."""
    means, rows = evaluated(kappa)
    placement = {tuple(row["lower_weak_ports"]): row["energy"] for row in rows}
    return {
        "coupling": kappa,
        "filed_class_among_420_classes": position(means[FILED_WEAK, FILED_PAIRS], list(means.values())),
        "filed_placement_among_28_placements": position(placement[FILED_WEAK], list(placement.values())),
        "filed_matching_attains_the_least_mean_of_its_placement": means[FILED_WEAK, FILED_PAIRS] == placement[FILED_WEAK],
    }


def charged_composite():
    """Item 7: the charged three-tag composite of the row 13 record by the same function."""
    _, edges, exchange, _, _ = context()
    deposit = json.loads(INPUTS["tagged_composites"].read_text())
    require(deposit["uud"]["weak_local_ports"] == list(CHARGED_WEAK), "Different filed charged preparation")
    charged = classes(CHARGED_OCCUPIED, 1)
    out = []
    for kappa in KAPPAS:
        means, rows = evaluated(kappa)
        charged_means = {(weak, pairs): mean_energy(source, edges, exchange, kappa)
                         for weak, entries in charged.items() for pairs, source in entries}
        values = {
            "charged_filed": charged_means[CHARGED_WEAK, FILED_PAIRS],
            "neutral_filed": means[FILED_WEAK, FILED_PAIRS],
            "charged_least": min(charged_means.values()),
            "neutral_least": min(row["energy"] for row in rows),
        }
        if kappa == FILED_KAPPA:
            require(str(values["charged_filed"]) == deposit["uud"]["source_mean"], "Different filed charged mean")
            require(str(values["neutral_filed"]) == deposit["udd"]["source_mean"], "Different filed neutral mean")
        out.append({
            "coupling": kappa,
            **{name: str(v) for name, v in values.items()},
            "neutral_minus_charged_filed": str(values["neutral_filed"] - values["charged_filed"]),
            "neutral_minus_charged_least": str(values["neutral_least"] - values["charged_least"]),
        })
    return {
        "charged_ports": list(CHARGED_OCCUPIED),
        "charged_stocks": len(CHARGED_OCCUPIED),
        "neutral_stocks": len(OCCUPIED),
        "charged_classes": sum(map(len, charged.values())),
        "equal_inventory": False,
        "by_coupling": out,
    }


def sector_minimum(kappa=FILED_KAPPA):
    """Item 7: lowest eigenvalue of the meter compressed to the zero-colour sector at each sharp placement."""
    _, edges, exchange, _, table = context()
    _, rows = evaluated(kappa)
    lowest = {}
    for weak, entries in table.items():
        sources = [source for _, source in entries]
        actions = [bridge.apply_twice_h(source, edges, exchange, kappa) for source in sources]
        gram = np.array([[bridge.inner(a, b) for b in sources] for a in sources], dtype=float)
        twice = np.array([[bridge.inner(a, b) for b in actions] for a in sources], dtype=float)
        weights, vectors = np.linalg.eigh(gram)
        keep = weights > SECTOR_TOLERANCE * weights.max()
        require(int(keep.sum()) == 5, "The zero-colour sector of six colours is not five-dimensional")
        frame = vectors[:, keep] / np.sqrt(weights[keep])
        lowest[weak] = float(np.linalg.eigvalsh(frame.T @ (twice / 2) @ frame)[0])
    least = min(lowest.values())
    selected = [weak for weak, value in lowest.items() if value - least <= SECTOR_TOLERANCE]
    others = [value for value in lowest.values() if value - least > SECTOR_TOLERANCE]
    by_weak = {tuple(row["lower_weak_ports"]): row for row in rows}
    load = {
        ",".join(map(str, weak)): {
            str(c): {k: by_weak[weak]["readings"][c][k]
                     for k in ("second_moment_e_range_squared", "moment_sign", "inner_charge_sign")}
            for c in by_weak[weak]["load_centres"]
        }
        for weak in selected
    }
    return {
        "coupling": kappa,
        "arithmetic": "floating point; levels separated at 1e-9",
        "lowest_eigenvalue_by_placement": [
            {"lower_weak_ports": list(weak), "value": round(value, 8),
             "least_three_pair_mean": str(by_weak[weak]["energy"])}
            for weak, value in lowest.items()
        ],
        "minimizing_set": [list(weak) for weak in selected],
        "least_value": round(least, 8),
        "gap_to_next_level": round(min(others) - least, 8) if others else 0.0,
        "load_rule_readings_on_the_set": load,
        "load_rule_moment_signs_on_the_set": sorted({r["moment_sign"] for rs in load.values() for r in rs.values()}),
        "contact_energy_centres_read": False,
    }


def report():
    require(preregistration_sha256() == PREREGISTRATION_SHA256, "The pre-registration text differs")
    filed = check_filed_class()
    owners, edges, _, _, _ = context()
    couplings = {str(kappa): verdict(kappa) for kappa in KAPPAS}
    _, rows = evaluated(FILED_KAPPA)
    main = couplings[str(FILED_KAPPA)]
    # The 28-placement control of check.py reads the moment averaged over the tied load centres.
    control = counts(sign_of(row["mean_load_moment"]) for row in rows)
    stored = json.loads(INPUTS["filed_profile"].read_text())["profile"]["all_28_charge_assignments_at_fixed_load"]
    require(control == stored, "Different sign count of the 28 placements")
    centres = {}
    for kappa in KAPPAS:
        for row in evaluated(kappa)[1]:
            centres.setdefault(tuple(row["lower_weak_ports"]), {}).update(row["readings"])
    positive = [couplings[str(k)] for k in KAPPAS if k > 0]

    def matchings_and_centres(c):
        return [(p["minimizing_matchings"], p["contact_centres_by_matching"]) for p in c["placements"]]

    same = {
        key: all(c[key] == positive[0][key] for c in positive)
        for key in ("minimizing_set", "moment_signs", "inner_charge_signs")
    }
    same["placements"] = all(matchings_and_centres(c) == matchings_and_centres(positive[0]) for c in positive)
    planted = [planted_control(rows, coefficient) for coefficient in (PLANT, -PLANT)]
    return {
        "schema": "oph.row14.placement-selection.v1",
        "release": RELEASE,
        "inputs_sha256": {name: sha256(path.read_bytes()).hexdigest() for name, path in INPUTS.items()},
        "preregistration_sha256": PREREGISTRATION_SHA256,
        "owners_stationary_home_donor": owners,
        "chamber_seams": len(edges),
        "occupied_home_ports": list(OCCUPIED),
        "energy": {
            "quantity": "exact mean of H = sum over seams of kappa (n_a - n_b)^2 + (I - S^E)/2 in a three-pair singlet state",
            "function": "binding_bridge.moments(binding_occupations.registered_source(pairs, weak), edges, exchange, kappa)[0]",
            "placement_energy": "least mean over the 15 matchings of the six colour ports",
            "meter": "commissioned beside the registered services; coupling 8 chosen",
        },
        "filed_class": filed,
        "sign_count_of_the_averaged_load_moment_over_28_placements": control,
        "readings_by_placement_and_centre": [
            {"lower_weak_ports": list(weak),
             "averaged_load_moment_e_range_squared": str(next(r for r in rows if tuple(r["lower_weak_ports"]) == weak)["mean_load_moment"]),
             "centres": {str(c): readings[c] for c in sorted(readings)}}
            for weak, readings in centres.items()
        ],
        "verdict": main["verdict"],
        "couplings": couplings,
        "coupling_scan": {
            "couplings": list(KAPPAS),
            "verdict_by_coupling": {k: c["verdict"] for k, c in couplings.items()},
            "same_minimizing_set_at_every_positive_coupling": same["minimizing_set"],
            "same_signs_at_every_positive_coupling": same["moment_signs"] and same["inner_charge_signs"],
            "same_matchings_and_contact_centres_at_every_positive_coupling": same["placements"],
            "minimizing_set_at_zero_coupling_equals_positive": couplings["0"]["minimizing_set"] == positive[0]["minimizing_set"],
            "selection_independent_of_the_coupling": main["verdict"] == "pass" and all(same.values()),
        },
        "controls": {
            "planted_energy": planted,
            "planted_energy_passes": all(p["follows_the_planted_term"] for p in planted),
            "relabelling": relabelling_control(),
            "filed_position": filed_position(),
            "reader_calibration": {
                "placements_meeting_the_sign_condition_alone_by_coupling": {
                    k: c["placements_meeting_the_sign_condition_alone_of_28"] for k, c in couplings.items()
                },
                "placements_meeting_it_at_zero_coupling": [
                    p["lower_weak_ports"] for p in couplings["0"]["placements"] if p["sign_condition_alone"]
                ],
            },
        },
        "charged_composite": charged_composite(),
        "colour_sector_minimum": sector_minimum(),
    }


def dumps(value, level=0):
    """JSON with one line for every value that holds no object."""
    pad = " " * level

    def flat(v):
        return not isinstance(v, dict) and (not isinstance(v, list) or all(flat(x) for x in v))

    if flat(value):
        return json.dumps(value, ensure_ascii=False)
    if isinstance(value, dict):
        body = [f"{pad} {json.dumps(str(k))}: {dumps(v, level + 1)}" for k, v in value.items()]
        return "{\n" + ",\n".join(body) + "\n" + pad + "}"
    return "[\n" + ",\n".join(f"{pad} {dumps(v, level + 1)}" for v in value) + "\n" + pad + "]"


def summary(result):
    """The tables of the README."""
    short = {"positive": "+", "negative": "−", "zero": "0", "indefinite": "±"}
    main = result["couplings"][str(FILED_KAPPA)]
    centres = {tuple(r["lower_weak_ports"]): r["centres"] for r in result["readings_by_placement_and_centre"]}
    lines = ["| Least mean | Lower weak ports | Load centre 0 | Load centre 5 | Contact-energy centres |",
             "| ---: | --- | --- | --- | --- |"]
    for placement in sorted(main["placements"], key=lambda p: (F(p["energy"]), p["lower_weak_ports"])):
        read = centres[tuple(placement["lower_weak_ports"])]

        def cell(c):
            r = read[str(c)]
            return f"{r['second_moment_e_range_squared'].replace('-', '−')}, {short[r['inner_charge_sign']]}"

        contact = sorted({c for cs in placement["contact_centres_by_matching"] for c in cs})
        lines.append(
            f"| {placement['energy']} | {placement['lower_weak_ports'][0]}, {placement['lower_weak_ports'][1]} "
            f"| {cell(0)} | {cell(5)} | {'; '.join(f'{c}: {cell(c)}' for c in contact)} |"
        )
    lines += ["", "| κ | Least mean | Placements at the minimum | Gap | Sign condition met alone, of 28 "
              "| Contact-energy centres on the minimum | Verdict |", "| ---: | ---: | ---: | ---: | ---: | --- | --- |"]
    for kappa, c in result["couplings"].items():
        chosen = {tuple(p) for p in c["minimizing_set"]}
        contact = sorted({x for p in c["placements"] if tuple(p["lower_weak_ports"]) in chosen
                          for cs in p["contact_centres_by_matching"] for x in cs})
        lines.append(
            f"| {kappa} | {next(iter(c['placement_energy_levels']))} | {len(c['minimizing_set'])} | {c['gap_to_next_level']} "
            f"| {c['placements_meeting_the_sign_condition_alone_of_28']} | {', '.join(map(str, contact))} | {c['verdict']} |"
        )
    return "\n".join(lines)


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    choice = cli.add_mutually_exclusive_group(required=True)
    choice.add_argument("--write", action="store_true")
    choice.add_argument("--verify", action="store_true")
    choice.add_argument("--summary", action="store_true", help="print the tables of the README")
    args = cli.parse_args()
    result = report()
    if args.summary:
        print(summary(result))
        return
    if args.write:
        OUT.write_text(dumps(result) + "\n", encoding="utf-8")
    require(matches(OUT, result), "Different placement-selection result")
    main_result = result["couplings"][str(FILED_KAPPA)]
    print(
        f"{'Wrote' if args.write else 'Verified'} the pre-registered verdict: {result['verdict']}. "
        f"{len(main_result['minimizing_set'])} of 28 placements at the least mean "
        f"{next(iter(main_result['placement_energy_levels']))}, gap {main_result['gap_to_next_level']}; "
        f"moment signs on the set: {', '.join(main_result['moment_signs'])}."
    )


if __name__ == "__main__":
    main()
