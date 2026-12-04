"""Acquire the stock, current and colour records crossing three nested source cuts."""

import argparse
from collections import Counter
from fractions import Fraction as Q
from itertools import product
import json
from math import log
from pathlib import Path
import subprocess

from ..rim_capacity.acquire import (
    ARCHIVE,
    MANIFESTS,
    agreement_book,
    coarse_rule,
    enrolled_graph,
    mounted_rows,
    outside_readers,
    read_kernel,
    require,
)
from ..rim_capacity.full_cut import JOINT, post_birth
from ..rim_capacity.receipt_verification import verify_receipt
from .radial import compare
from .ranging import qualify
from . import spacetime

HERE = Path(__file__).resolve().parent


def outward_paths(owners, peers):
    region = set(owners)
    cuts = []
    for _ in range(3):
        links = sorted(
            (i, j) for i in region for j in peers(i).values() if j not in region
        )
        require(all(i in peers(j).values() for i, j in links), "Nonreciprocal crossing")
        cuts.append(dict(region=sorted(region), crossings=links))
        region.update(j for i, j in links)
    options = [
        [
            (a, b, c, d)
            for i, c in cuts[1]["crossings"]
            if i == b
            for j, d in cuts[2]["crossings"]
            if j == c
        ]
        for a, b in JOINT
    ]
    paths = next(paths for paths in product(*options) if len(set(sum(paths, ()))) == 20)
    return cuts, paths


def read_cut(archive, radius, kernel):
    row = mounted_rows(archive, radius)
    owners, words, _, _ = agreement_book(row, coarse_rule())
    cuts, paths = outward_paths(owners, enrolled_graph(row))
    arms = json.loads(
        subprocess.check_output(
            ["node", str(HERE / "three_cuts.mjs")],
            input=json.dumps(dict(paths=paths)),
            text=True,
        )
    )
    require(
        arms["digest"] == kernel["digest"],
        "Mismatch between preparation and readout kernels",
    )
    # Calibrate the named receivers' coloured stock and signed pointer on each edge.
    links = [(p[k], p[k + 1]) for p in paths for k in range(3)]
    readers, _, digest = outside_readers(links)
    require(digest == kernel["digest"], "Different colour-read and exchange kernels")
    cases = []
    source_marginals = []
    for opening, (signs, weight) in sorted(words.items()):
        distributions = [Counter() for _ in cuts]
        active = {pilot: [Q(0) for _ in cuts] for pilot in (0, 4)}
        marginals = [Counter() for _ in owners]
        for stocks, probability in post_birth(
            opening, owners, kernel["columns"]
        ).items():
            for slot, stock in enumerate(stocks):
                marginals[slot][stock] += probability
            observed = [[] for _ in cuts]
            for i, p in enumerate(paths):
                label = stocks[owners.index(p[0])]
                column = arms["columns"][i][label]
                for k, (arrived, flux) in enumerate(column["exchanged"]):
                    word = readers[3 * i + k][label]
                    require(
                        arrived == label and flux == word[1],
                        "Uncalibrated transported mark",
                    )
                    observed[k].append(tuple(word))
                for pilot in active:
                    branches = column["passive"][str(pilot)]
                    require(
                        sum(b["quarterWeight"] for b in branches) == 4,
                        "Repair normalization",
                    )
                    for branch in branches:
                        for k, (arrived, flux) in enumerate(branch["readings"]):
                            if arrived != pilot or flux != 0:
                                active[pilot][k] += probability * Q(
                                    branch["quarterWeight"], 4
                                )
            for k, record in enumerate(observed):
                distributions[k][tuple(record)] += probability
        source_marginals.append(marginals)
        d = 4 * weight
        for dist in distributions:
            require(
                len(dist) == d and set(dist.values()) == {Q(1, d)},
                "Loss or bias on an outer cut",
            )
        cases.append(
            dict(
                opening=opening,
                agreement=signs[0] == signs[1],
                weight=weight,
                exchanged_counts=[len(dist) for dist in distributions],
                changed_receivers={
                    str(k): list(map(str, v)) for k, v in active.items()
                },
            )
        )
    means = {}
    slopes = []
    for x in (Q(6, 11), Q(25, 44)):
        probabilities = [
            case["weight"] * (x / 72 if case["agreement"] else (1 - x) / 60)
            for case in cases
        ]
        require(sum(probabilities) == 1, "Source was not normalized")
        active = {}
        for pilot in (0, 4):
            active[str(pilot)] = [
                str(
                    sum(
                        p * Q(case["changed_receivers"][str(pilot)][k])
                        for p, case in zip(probabilities, cases, strict=True)
                    )
                )
                for k in range(3)
            ]
        logs = [
            sum(
                float(p) * log(case["exchanged_counts"][k])
                for p, case in zip(probabilities, cases, strict=True)
            )
            for k in range(3)
        ]
        means[str(x)] = dict(
            native_repair_mean_changed=active, exchange_mean_log_count=logs
        )
        slopes.append(logs)
    require(
        all(abs(b - a + log(5) / 264) < 1e-13 for a, b in zip(*slopes)),
        "Source contrast differed on the three relays",
    )
    return dict(
        cuts=cuts,
        paths=paths,
        openings=cases,
        readings=means,
        spacetime=spacetime.read(row, enrolled_graph(row), owners),
        free_tag=qualify(paths, owners, cases, source_marginals, enrolled_graph(row)),
    )


def measure(archive):
    kernel = read_kernel()
    near = read_cut(archive, 3000, kernel)
    far = read_cut(archive, 7904, kernel)
    require(near == far, "Nested Level 202 replays differ")
    return dict(
        release="20261203-electric-seams-v1",
        manifests=MANIFESTS,
        wasm_sha256=kernel["digest"],
        source=near,
        geometric_control=compare(),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path, default=ARCHIVE)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    result = measure(args.archive)
    receipt = HERE / "readings.json"
    if args.verify:
        fields = {
            "source.readings." + x + ".exchange_mean_log_count[]"
            for x in ("6/11", "25/44")
        }
        fields.add("source.free_tag.hand_swap_probabilities[]")
        fields.update(
            "source.free_tag.paths[].arms." + gate + "." + x + ".contrasts[][]"
            for gate in ("open", "parked")
            for x in ("6/11", "25/44")
        )
        fields.update(
            "geometric_control." + k
            for k in ("held_radius", "area_change", "matched_volume")
        )
        fields.update(
            "geometric_control.cases[]." + k
            for k in (
                "core_radius",
                "mass_length",
                "matched_volume",
                "exterior_shell_volume",
                "inferred_mass_length",
                "held_acceleration_change",
            )
        )
        verify_receipt(receipt, result, fields, 2e-10)
        print(
            "Verified all three cuts, both repair controls and the independent exterior volume test."
        )
    else:
        receipt.write_text(json.dumps(result, indent=2) + "\n")
