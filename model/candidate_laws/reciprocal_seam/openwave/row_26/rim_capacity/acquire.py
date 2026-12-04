"""Recover the completion alphabet outside the six-owner source and survey its causal records."""

import argparse
from collections import Counter
from fractions import Fraction
from itertools import combinations, product
import json
from math import log
from pathlib import Path
import subprocess

import numpy as np

from model.experiments.joined_seam.replay import KAPPA
from ....electric import swap_term
from ....observer_tests.causality.causal_reading import (
    PLACEMENT,
    RESULT,
    run as central_replay,
)
from ...row_12.interior_reference import local_readers
from ..agreed_records.replay import (
    ARCHIVE,
    BIRTHS,
    EXTERIOR,
    GUARD,
    MANIFESTS,
    PRIVATE,
    SHARED,
    agreement_book,
    coarse_rule,
    enrolled_graph,
    inventory,
    load,
    mounted_rows,
    read_kernel,
    relay,
    require,
)

from .radial import radial_control, protected_probe

HERE = Path(__file__).resolve().parent
OUTSIDE = (EXTERIOR, 1597173373)
# Stationary spatial chart for the marked home, first-report and version-eight events.
# Integers are chart coordinates, never a calibration of physical length.
POSITIONS = {
    1597173348: (-19, -160, 43),
    1597173349: (-31, -43, 61),
    1597173350: (-29, -159, 36),
    1597173351: (-41, -110, 16),
    1597173354: (-70, 1, -41),
    1597173355: (-42, -46, -102),
    1597173356: (77, -95, 60),
    1597173357: (0, 0, 0),
    1597173358: (89, -74, -30),
    1597173359: (71, -40, 0),
    1597173365: (-131, -35, 0),
    1597173370: (-82, -70, 119),
    1597173371: (-22, -105, 164),
    1597173373: (-145, -76, 69),
    1597173375: (-204, -126, 40),
}


def outside_readers(seams=None):
    command = ["node", str(HERE / "exchange.mjs")]
    if seams is not None:
        command.append(json.dumps(seams))
    instrument = json.loads(subprocess.check_output(command, text=True))
    # The established coloured-stock analyser reads two qutrits. Marginalize a
    # stationary comparison partner. Only the receiving observer's outcome is retained.
    readers, _ = local_readers()
    colour_read = readers[0]
    cycle = np.roll(np.eye(3), 1, axis=0)
    confusion = []
    outcomes = []
    for column in instrument["columns"]:
        decoded = []
        for label, (arrived, flux) in enumerate(column):
            term = swap_term(label, 4)
            require(
                term.right == arrived and -term.flux == flux,
                "Independent exchange disagrees",
            )
            pointer = (load(arrived), flux)
            colour = None
            if pointer == (1, 1):
                ray = np.eye(3)[:, arrived - 1]
                partner = np.eye(3)[:, 0]
                calibrated = colour_read @ np.kron(ray, partner)
                probabilities = abs(calibrated.reshape(3, 3)) ** 2
                colour = int(np.argmax(probabilities.sum(axis=1)))
                require(
                    probabilities.sum(axis=1)[colour] == 1,
                    "Ambiguous comparison colour",
                )
                shifted = np.kron(cycle @ ray, partner)
                corrected = np.kron(cycle.T, np.eye(3)) @ shifted
                require(
                    np.array_equal(colour_read @ corrected, calibrated),
                    "Chart correction failed",
                )
                confusion.append(
                    [
                        colour,
                        int(
                            np.argmax(
                                (abs(colour_read @ shifted) ** 2)
                                .reshape(3, 3)
                                .sum(axis=1)
                            )
                        ),
                    ]
                )
            decoded.append((*pointer, colour))
        require(len(set(decoded)) == 7, "Outside instrument merged sharp records")
        outcomes.append(decoded)
    return outcomes, confusion, instrument["sha256"]


def fibres(owners, accepted, detector, kernel):
    choices = ((0,), (1, 2, 3, 4, 5), (6,))
    slots = {a: i for i, a in enumerate(owners)}
    records = []
    for w, (signs, native_weight) in sorted(accepted.items()):
        full = set()
        coarse = Counter()
        charge = Counter()
        for fine in product(*(choices[k] for k in w)):
            exits = {fine}
            for pair in SHARED:
                i, j = (slots[a] for a in pair)
                post = set()
                for pre in exits:
                    distinct = kernel["columns"][f"{pre[i]},{pre[j]}"]
                    for left, right, _, weight in distinct:
                        require(weight > 0, "Null branch")
                        updated = list(pre)
                        updated[i], updated[j] = left, right
                        require(
                            (load(left) != load(pre[i])) == (pair in BIRTHS),
                            "Wrong birth history",
                        )
                        post.add(tuple(updated))
                exits = post
            observed = {
                tuple(
                    detector[k][exit[slots[a]]] for k, a in enumerate((GUARD, PRIVATE))
                )
                for exit in exits
            }
            require(
                len(observed) == 1, "A birth branch changes a guard's delivered reading"
            )
            outside = observed.pop()
            full.add(outside)
            coarse[tuple(signal[0] for signal in outside)] += 1
            charge[tuple(signal[:2] for signal in outside)] += 1
        require(
            len(full) == native_weight and len(coarse) == 1,
            "Receiver capacity differs from the native weight",
        )
        records.append(
            dict(
                opening=w,
                signs=signs,
                ordinary_weight=native_weight,
                distinct_full_completions=len(full),
                distinct_charge_completions=len(charge),
                charge_multiplicities=sorted(charge.values()),
                eligible_guard_count=sum(w[slots[a]] == 1 for a in (GUARD, PRIVATE)),
            )
        )
    return records


def order_survey(row, owners, accepted):
    peers = enrolled_graph(row)
    homes = sorted(set(owners) | set(OUTSIDE))
    origins = sorted({a for b in homes for a in (b, *peers(b).values())})
    require(set(origins) == set(POSITIONS), "Survey aperture changed")
    events = [(a, 0) for a in origins] + [(h, t) for t in (1, 8) for h in homes]
    depths = {h: inventory(h, peers, stop=8) for h in homes}
    acquired = {
        h: relay(h, depths[h], row, peers, lambda a, b: 0, stop=8)[0] for h in homes
    }
    require(
        all(
            set(origins) <= set(j) and max(v[0] for v in j.values()) == 8
            for j in acquired.values()
        ),
        "Final observer lacks a source or version",
    )
    counts = Counter()
    margins = []
    for (a, t), (b, u) in combinations(events, 2):
        # Events are ordered by retained version. At equal version they are distinct.
        d2 = sum((v - w) ** 2 for v, w in zip(POSITIONS[a], POSITIONS[b], strict=True))
        interval = (100 * (u - t)) ** 2 - d2
        observed = u > t and acquired[b].get(a, (9,))[0] <= u - t
        require(
            (interval > 0) == observed and interval != 0,
            "Chart changes a marked causal relation",
        )
        counts["ordered" if observed else "unordered"] += 1
        margins.append(abs(interval))
    # Independently rerun both outside journals for every changed six-load preparation.
    profiles = {
        h: {(a, k, port) for a, (k, port, _) in acquired[h].items()} for h in OUTSIDE
    }
    for w in accepted:
        held = dict(zip(owners, w, strict=True))

        def prepared(a):
            links, r = row(a)
            if a in held:
                r = r.copy()
                r[0] = held[a]
            return links, r

        for h in OUTSIDE:
            journal = relay(h, depths[h], prepared, peers, lambda a, b: 0, stop=8)[0]
            require(
                {(a, k, port) for a, (k, port, _) in journal.items()} == profiles[h]
                and all(journal[a][2] == v for a, v in held.items()),
                "Outside reader loses a word or changes its unmarked history",
            )
    boundary = sorted(
        (a, b) for a in owners for b in peers(a).values() if b not in owners
    )
    require(
        all((g, h) in boundary for g, h in zip((GUARD, PRIVATE), OUTSIDE, strict=True)),
        "Missing rim seam",
    )
    return dict(
        positions=POSITIONS,
        named_events=events,
        pair_counts=counts,
        min_strict_squared_margin=min(margins),
        enrolled_rim=boundary,
        minimum_squared_radius_from_centre=min(
            sum(k * k for k in v) for a, v in POSITIONS.items() if a != GUARD
        ),
        outside_journals={
            h: dict(
                distinct_origins_by_version=[
                    sum(k <= n for _, k, _ in profiles[h])
                    for n in (0, 1, 2, 3, 4, 5, 6, 7, 8)
                ],
                source_first_versions=[acquired[h][a][0] for a in owners],
            )
            for h in OUTSIDE
        },
    )


def stored_material(owners, accepted, enrollment, kernel):
    # Measure the source AFTER both births, before the guards' later primary contacts.
    # All exterior pilots are neutral upper singles. Each measured term lives
    # on one bond; repeated copies read incompatible bond projectors separately.
    slots = {a: i for i, a in enumerate(owners)}
    choices = ((0,), tuple(range(1, 6)), (6,))
    bonds = [
        (guard, neighbour)
        for guard in (GUARD, PRIVATE)
        for neighbour in enrollment[guard]
    ]
    require(
        len(bonds) == 6
        and all(neighbour not in (GUARD, PRIVATE) for _, neighbour in bonds),
        "Wrong contrast supports",
    )
    rows = []
    for word, (_, weight) in sorted(accepted.items()):
        total = Fraction(0)
        internal = Fraction(0)
        for fine in product(*(choices[k] for k in word)):
            exits = Counter({fine: Fraction(1)})
            for a, b in SHARED:
                i, j = slots[a], slots[b]
                post = Counter()
                for pre, prior in exits.items():
                    for lout, rout, _, q in kernel["columns"][f"{pre[i]},{pre[j]}"]:
                        new = list(pre)
                        new[i], new[j] = lout, rout
                        post[tuple(new)] += prior * Fraction(q, 4)
                exits = post
            require(sum(exits.values()) == 1, "Lost formation probability")
            for pre, prior in exits.items():
                for guard, neighbour in bonds:
                    left = pre[slots[guard]]
                    right = pre[slots[neighbour]] if neighbour in slots else 4
                    exchange = swap_term(left, right, 0)
                    # For any orthogonal input stocks the exchanged branch has
                    # zero overlap, even if the electric pointer also changes.
                    overlap = int(
                        (exchange.left, exchange.right, exchange.flux)
                        == (left, right, 0)
                    )
                    odd = Fraction(1 - overlap, 2)
                    reading = KAPPA * (load(left) - load(right)) ** 2 + odd
                    total += prior * reading / weight
                    if neighbour in slots:
                        internal += prior * reading / weight
        extremes = sum(word[slots[g]] != 1 for g in (GUARD, PRIVATE))
        require(
            total == Fraction(12, 5) + 3 * (KAPPA + Fraction(1, 10)) * extremes,
            "Calibrated resident-bond energy differs from the complete detector",
        )
        rows.append(
            dict(
                opening=word,
                extreme_guards=extremes,
                all_six_bonds=str(total),
                internal_only=str(internal),
            )
        )
    # A change at the common guard crosses two internal bonds while the private
    # guard crosses one. Omitting boundary bonds really loses the one common calibration.
    control = [
        r["internal_only"]
        for r in rows
        if r["opening"] in ((2, 0, 2, 1, 0, 2), (2, 0, 2, 2, 0, 1))
    ]
    require(len(set(control)) == 2, "Cropped probe cannot resolve the expected switch")
    return dict(
        calibrated_kappa=KAPPA,
        guard_bonds=bonds,
        readings=rows,
        energy_per_extra_extreme=str(3 * (KAPPA + Fraction(1, 10))),
    )


def entropy(p):
    return -sum(float(q) * log(float(q)) for q in p if q)


def comparisons(words):
    ordinary = Fraction(6, 11)
    h0 = entropy([Fraction(w["ordinary_weight"], 132) for w in words])
    results = {}
    for x in (ordinary, Fraction(25, 44), Fraction(3, 4)):
        p = [
            w["ordinary_weight"]
            * (x / 72 if w["signs"][0] == w["signs"][1] else (1 - x) / 60)
            for w in words
        ]
        require(sum(p) == 1, "Unnormalised source")
        rim = sum(
            float(q) * log(w["distinct_full_completions"])
            for q, w in zip(p, words, strict=True)
        )
        charge_rim = sum(
            float(q)
            * entropy(
                [Fraction(k, w["ordinary_weight"]) for k in w["charge_multiplicities"]]
            )
            for q, w in zip(p, words, strict=True)
        )
        joint = entropy(p) + rim
        d = sum(
            float(q) * log(float(q / Fraction(w["ordinary_weight"], 132)))
            for q, w in zip(p, words, strict=True)
        )
        require(
            abs(joint + d - log(132)) < 1e-13
            and abs(rim - float((11 - x) / 6) * log(5)) < 1e-13,
            "Observed capacity or finite bound failed",
        )
        results[str(x)] = dict(
            interior_entropy=entropy(p),
            interior_change=entropy(p) - h0,
            mean_rim_log_completions=rim,
            mean_charge_only_conditional_entropy=charge_rim,
            rim_change=-float(x - ordinary) * log(5) / 6,
            relative_entropy=d,
            joint_entropy=joint,
        )
    require(
        results["25/44"]["interior_change"] > 0
        and results["3/4"]["interior_change"] < 0,
        "Finite change mistaken for derivative",
    )
    return results


def observer_zero_control(archive):
    verified = central_replay(archive)
    require(
        json.loads(json.dumps(verified)) == json.loads(RESULT.read_text()),
        "Observer zero history changed",
    )
    chart = json.loads(PLACEMENT.read_text())
    lift = chart["nonplanar_order_witness"]
    spots = {}
    for (home, _), (_, x, y) in zip(
        chart["events_in_coordinate_order"],
        chart["flat_two_space_one_time_coordinates_t_x_y"],
        strict=True,
    ):
        place = (
            x,
            y,
            lift["chosen_z_chart_units"]
            if home == lift["owner_given_nonzero_z"]
            else 0,
        )
        require(
            home not in spots or spots[home] == place,
            "Moving observer in stationary central survey",
        )
        spots[home] = place
    require(spots[verified["centre_offset"]] == (0, 0, 0), "Wrong central observer")
    return dict(
        centre=verified["centre_offset"],
        placement_sha256=verified["placement_sha256"],
        pairs=lift["all_pair_check_for_nonplanar_placement"],
        releases=radial_control(spots, (1597151106, 1597151107)),
    )


def measure(archive):
    readers, control, digest = outside_readers()
    kernel = read_kernel()
    require(kernel["digest"] == digest, "Two different kernels")
    cuts = []
    for radius in (3000, 7904):
        row = mounted_rows(archive, radius)
        owners, accepted, _, _ = agreement_book(row, coarse_rule())
        cuts.append(
            (
                owners,
                accepted,
                order_survey(row, owners, accepted),
                protected_probe(kernel, row, enrolled_graph(row), OUTSIDE),
            )
        )
    require(cuts[0] == cuts[1], "The two central apertures disagree")
    owners, accepted, survey, probes = cuts[0]
    peers = enrolled_graph(row)
    energy = stored_material(
        owners, accepted, {g: list(peers(g).values()) for g in (GUARD, PRIVATE)}, kernel
    )
    words = fibres(owners, accepted, readers, kernel)
    require(
        sum(w["distinct_full_completions"] for w in words) == 132,
        "Incomplete joint register",
    )
    return dict(
        release="20261203-electric-seams-v1",
        manifests=MANIFESTS,
        wasm_sha256=digest,
        owners=owners,
        exterior_receivers=OUTSIDE,
        reader_columns=readers,
        misaligned_colour_control=control,
        conditional_words=words,
        comparisons=comparisons(words),
        resident_guard_bond_energy=energy,
        causal_survey=survey,
        observer_zero_published_chart=observer_zero_control(archive),
        radial_controls=radial_control(POSITIONS, OUTSIDE),
        sharp_release_readers=probes,
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--archive", type=Path, default=ARCHIVE)
    cli.add_argument("--verify", action="store_true")
    args = cli.parse_args()
    result = json.dumps(measure(args.archive), indent=2) + "\n"
    if args.verify:
        require(
            result == (HERE / "receipt.json").read_text(), "Observer receipt changed"
        )
        print(
            "Verified both outside readers, all 132 joint records, and the shared causal chart on both cuts."
        )
    else:
        print(result, end="")
