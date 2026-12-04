"""Measure the ordinary-bond contrast that transports the six-owner source through a strain assay."""

import argparse
from collections import Counter
from fractions import Fraction as Q
from itertools import product
import json
from pathlib import Path

from ....electric import repair_terms, swap_term
from ..rim_capacity.acquire import (
    ARCHIVE,
    MANIFESTS,
    KAPPA,
    GUARD,
    PRIVATE,
    BIRTHS,
    SHARED,
    agreement_book,
    coarse_rule,
    mounted_rows,
    enrolled_graph,
    load,
    require,
)
from ...row_29.finite_pulse import edge

HERE = Path(__file__).resolve().parent
BINS = tuple(product((-1, 0, 1), repeat=2))


def source_transfer(rows, contrast):
    """Predict the held material energy from the two separately read currents."""

    def measured(book):
        weight = sum(row["weight"] for row in book)
        keys = (
            "current_left",
            "current_right",
            "current_product",
            "equal_transfers",
            "energy",
            "agreement",
            "extreme_guards",
            *BINS,
        )
        return {
            key: sum(row[key] * row["weight"] for row in book) / weight for key in keys
        }

    same = measured([row for row in rows if row["agreement"]])
    opposite = measured([row for row in rows if not row["agreement"]])

    def prepare(x):
        return {key: x * same[key] + (1 - x) * opposite[key] for key in same}

    native, held = (prepare(x) for x in (Q(6, 11), Q(25, 44)))
    conditioned = measured([row for row in rows if row["guard_single"]])
    equal_mix = prepare(Q(1, 2))
    require(native == measured(rows), "Ordinary reference weights changed")
    for panel in (native, held, conditioned, equal_mix):
        require(panel["current_left"] == panel["current_right"] == 0, "Biased current")
        require(
            panel["current_product"] == (2 * panel["agreement"] - 1) / 4,
            "Unmatched current ledger",
        )
        require(panel["equal_transfers"] == panel["agreement"] / 4, "Wrong pilot gate")
    delta = held["current_product"] - native["current_product"]
    predicted = contrast * delta
    require(
        native["current_product"] == Q(1, 44)
        and delta == Q(1, 88)
        and predicted == held["energy"] - native["energy"],
        "Held source transfer failed",
    )
    require(
        equal_mix["agreement"] == conditioned["agreement"] == Q(1, 2),
        "Archived guard conditioning changed",
    )
    require(
        all(equal_mix[t] == conditioned[t] for t in BINS)
        and equal_mix["energy"] - conditioned["energy"] == Q(81, 40),
        "The same-current comparison lost its energy difference",
    )
    for row in rows:
        n = row["extreme_guards"]
        require(
            sum(v[0] for v in row["means"]) == 3 * n
            and sum(v[1] for v in row["means"]) == Q(27, 5) + 3 * n / 10
            and row["energy"] == Q(27, 5) + 3 * contrast * n,
            "Guard count fails to recover the mean material energy on this opening",
        )

    def record(v):
        return {k: str(x) for k, x in v.items() if k not in BINS} | {
            "signed_joint_probabilities": [
                [str(v[i, j]) for j in (-1, 0, 1)] for i in (-1, 0, 1)
            ]
        }

    return dict(
        ordinary=record(native),
        held=record(held),
        equal_sign_mix=record(equal_mix),
        initial_guard_single=record(conditioned),
        held_covariance_change_in_e_squared=str(delta),
        predicted_material_energy_change=str(predicted),
        measured_material_energy_change=str(held["energy"] - native["energy"]),
        coarse_openings=[
            dict(
                loads=row["opening"],
                extreme_guards=str(row["extreme_guards"]),
                mean_energy=str(row["energy"]),
            )
            for row in rows
        ],
    )


def experiment(archive):
    apertures = []
    for radius in (3000, 7904):
        row = mounted_rows(archive, radius)
        neighbours = enrolled_graph(row)
        owners, words, _, _ = agreement_book(row, coarse_rule())
        bonds = sorted({edge(a, b) for a in owners for b in neighbours(a).values()})
        apertures.append((owners, words, bonds))
    require(apertures[0] == apertures[1], "Unmatched stress aperture")
    owners, words, bonds = apertures[0]
    sites = sorted({a for b in bonds for a in b})
    index = {a: i for i, a in enumerate(sites)}

    def matrix_action(key, a, b, kind):
        stocks, flux, collars = key
        i, j = index[a], index[b]
        k = bonds.index(edge(a, b))
        sign = 1 if a < b else -1
        if kind == "exchange":
            ops = [swap_term(stocks[i], stocks[j], sign * flux[k])]
        else:
            ops = repair_terms(stocks[i], stocks[j], sign * flux[k])
        for t in ops:
            new = list(stocks)
            new[i], new[j] = t.left, t.right
            currents = list(flux)
            currents[k] = sign * t.flux
            yield (
                (
                    tuple(new),
                    tuple(currents),
                    collars if t.collar is None else (*collars, t.collar),
                ),
                Q(t.amplitude),
            )

    rows = []
    heads = [bonds.index(edge(a, b)) for a, b in BIRTHS]
    for word, (signs, weight) in sorted(words.items()):
        moments = [[Q(0)] * 3 for _ in bonds]
        currents = Counter()
        fine_count = 0
        for fine in product(*[((0,), tuple(range(1, 6)), (6,))[w] for w in word]):
            fine_count += 1
            prepare = dict(zip(owners, fine, strict=True))
            initial = (tuple(prepare.get(a, 4) for a in sites), (0,) * len(bonds), ())
            wave = {initial: Q(1)}
            for a, b in SHARED:
                updated = Counter()
                for old, amp in wave.items():
                    for nxt, coef in matrix_action(old, a, b, "repair"):
                        updated[nxt] += amp * coef
                wave = updated
            require(
                sum(c * c for c in wave.values()) == 1,
                "Unnormalized post-birth acquisition",
            )
            for (stocks, flux, _), amp in wave.items():
                left, right = (Q(flux[i], 3) for i in heads)
                currents["current_left"] += amp**2 * left
                currents["current_right"] += amp**2 * right
                currents["current_product"] += amp**2 * left * right
                currents["equal_transfers"] += amp**2 * (left * right == 1)
                currents[left, right] += amp**2
                n = sum(load(stocks[index[g]]) != 1 for g in (GUARD, PRIVATE))
                require(
                    n == sum(word[owners.index(g)] != 1 for g in (GUARD, PRIVATE)),
                    "A primary changed the declared guard count",
                )
                currents["extreme_guards"] += amp**2 * n
            for k, (a, b) in enumerate(bonds):
                i, j = index[a], index[b]
                overlap = Q(0)
                for key, amp in wave.items():
                    stocks, flux, _ = key
                    ((swapped, coef),) = matrix_action(key, a, b, "exchange")
                    overlap += amp * coef * wave.get(swapped, 0)
                    moments[k][0] += amp**2 * (load(stocks[i]) - load(stocks[j])) ** 2
                    moments[k][2] += amp**2 * flux[k] ** 2 / 2
                moments[k][1] += (1 - overlap) / 2
        require(fine_count == weight, "Changed ordinary opening weight")
        rows.append(
            dict(
                opening=word,
                agreement=Q(signs[0] == signs[1]),
                guard_single=word[owners.index(GUARD)] == 1,
                energy=sum(KAPPA * m[0] + m[1] for m in moments) / weight,
                **{
                    key: currents[key] / weight
                    for key in (
                        "current_left",
                        "current_right",
                        "current_product",
                        "equal_transfers",
                        "extreme_guards",
                    )
                },
                weight=weight,
                means=[[v / weight for v in m] for m in moments],
            )
            | {t: currents[t] / weight for t in BINS}
        )
    slopes = []
    for k, (a, b) in enumerate(bonds):

        def average(arm, t):
            chosen = [v for v in rows if v["agreement"] == arm]
            return sum(v["weight"] * v["means"][k][t] for v in chosen) / sum(
                v["weight"] for v in chosen
            )

        slopes.append([average(True, t) - average(False, t) for t in range(3)])
    ordinary = [sum(s[t] for s in slopes) for t in range(3)]
    changed = [b for b, s in zip(bonds, slopes, strict=True) if any(s)]
    require(
        ordinary == [Q(1, 2), Q(1, 20), Q(0)]
        and set(changed) == {b for b in bonds if GUARD in b},
        "Other contacts change the source-budget contrast",
    )

    # Calibrate with a separate ordinary single bond. A sharp unequal pair
    # has zero full-swap overlap, equal labels have one, at any prior pointer.
    def ordinary_pair(left, right):
        term = swap_term(left, right, 7)
        overlap = int((left, right, 7) == (term.left, term.right, term.flux))
        return ((load(left) - load(right)) ** 2, Q(1 - overlap, 2))

    def comparator(extreme_stock, neighbour):
        extreme = ordinary_pair(extreme_stock, neighbour)
        mixed = [ordinary_pair(q, neighbour) for q in range(1, 6)]
        return [Q(extreme[t]) - sum(v[t] for v in mixed) / 5 for t in (0, 1)]

    for extreme_stock, neighbour in product((0, 6), range(1, 6)):
        require(
            comparator(extreme_stock, neighbour) == [2 * v for v in ordinary[:2]],
            "Ordinary stress transfer failed",
        )
    D = Q(KAPPA) + Q(1, 10)
    # Controls describe known material gain variations per log length, not
    # a measured change of proper volume on the candidate.
    controls = [(Q(0), Q(0)), (Q(2), Q(-1)), (Q(9), Q(0))]
    return dict(
        manifests=MANIFESTS,
        source=owners,
        incident_and_crossing_bonds=bonds,
        fine_source_preparations=sum(r["weight"] for r in rows),
        columns=[
            "load contrast squared",
            "odd exchange projector",
            "squared primary flux over two",
        ],
        per_unit_agreement=[[str(v) for v in s] for s in slopes],
        responding_bonds=changed,
        source_slopes=[str(v) for v in ordinary],
        native_material_energy_slope=str(ordinary[0] * KAPPA + ordinary[1]),
        ordinary_single_bond_contrast=str(D),
        paired_current_transfer=source_transfer(rows, D),
        known_strain_response_controls=[
            dict(
                contrast_gain_derivative=str(k),
                exchange_gain_derivative=str(j),
                active_energy_slope=str(
                    ordinary[0] * (KAPPA - k) + ordinary[1] * (1 - j)
                ),
            )
            for k, j in controls
        ],
        scope="All enrolled load-contrast and exchange terms touching the six prepared owners. Exterior comparison pilots are upper singles. Primary flux is a relative, zero-increment reference. Mechanical stress needs an independently surveyed reversible dilation, boundary work accounting and transport of the same source. Controls on hypothetical gain derivatives are not a native pressure measurement.",
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--archive", type=Path, default=ARCHIVE)
    cli.add_argument("--verify", action="store_true")
    args = cli.parse_args()
    out = json.dumps(experiment(args.archive), indent=2) + "\n"
    if args.verify:
        require(
            out == (HERE / "ordinary-stress.json").read_text(),
            "Changed strain transfer experiment",
        )
        print(
            "Verified all incident bonds, coherent exchange contributions and independent ordinary-stock transfer."
        )
    else:
        print(out, end="")
