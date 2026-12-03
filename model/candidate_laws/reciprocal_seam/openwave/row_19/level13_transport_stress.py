"""Read the source's native transfer covariance and assay work before and after repair."""

import argparse
from collections import Counter
from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path

import sympy as sp

from .level13_displacement import SOURCE, V3, WORDS, history_in_arm, summaries
from .overlap_meter import CORRELATED, FAIR, mean
from ..row_30.cross_level import level13_rows, require
from ...thermal_probes.material.level13_source import replay
from ...thermal_probes.work.work_probe import MAX_WEIGHT, instrument, step

RESULT = Path(__file__).with_name("level13-transport-stress.json")


def oriented_current(history, edge):
    """One positive inventory unit moves from the lower to the higher address."""
    a, b = edge
    event = next((e for e in history(a)[2] if e[1] == b), None)
    if event is None:
        return 0
    rank, _, own, peer, strict = event
    reverse = next(e for e in history(b)[2] if e[1] == a)
    require(reverse == (rank, a, peer, own, strict), "Uncorroborated transfer")
    return strict * (own - peer) // 2


def transfer_covariance(spec, histories):
    changed = sorted(
        {
            tuple(event["sites"])
            for arm in spec["arms"].values()
            for event in arm["changed_contacts"]
        }
    )
    flows = {
        edge: [oriented_current(histories[w], edge) for w in WORDS] for edge in changed
    }
    branches = {e: v for e, v in flows.items() if len(set(v)) > 1}
    records = sp.Matrix(list(branches.values()))
    difference = (
        records
        * sp.diag(*[sp.Rational(c - f, 16) for f, c in zip(FAIR, CORRELATED)])
        * records.T
    )
    require(
        all(Counter((v[0], v[3])) == Counter((v[1], v[2])) for v in flows.values()),
        "Single-link transfer marginal changed",
    )
    require(
        difference.is_symmetric() and difference.rank() == 2,
        "Incorrect transfer covariance",
    )
    sites = spec["meter_sites"]
    counts = [
        sum(
            e[4] and e[2] == 0 and e[1] not in sites
            for owner in sites
            for e in histories[w](owner)[2]
        )
        for w in WORDS
    ]
    require(counts == [0, 1, 1, 2], "Unverified source influx")
    central = [oriented_current(histories[w], tuple(sorted(sites))) for w in WORDS]
    variance = [
        mean([n * n for n in counts], p) - mean(counts, p) ** 2
        for p in (FAIR, CORRELATED)
    ]
    return {
        "changed_primary_records_checked": len(changed),
        "current_edges_in_covariance_order": list(branches),
        "currents_by_word": list(branches.values()),
        "covariance_change": [[str(c) for c in row] for row in difference.tolist()],
        "covariance_change_eigenvalues": {
            str(v): n for v, n in difference.eigenvals().items()
        },
        "native_current_across_source_seam": central,
        "incoming_units_at_the_two_source_stations": summaries(counts),
        "incoming_count_variance_fair_correlated": list(map(str, variance)),
    }


def rearrangement_theorem(spec, histories):
    changed = sorted(
        {int(k) for arm in spec["arms"].values() for k in arm["terminal_changes"]}
    )
    profiles = {k: tuple(histories[w](k)[1] for w in WORDS) for k in changed}
    expected = {(0, 0, 1, 1), (1, 1, 0, 0), (0, 1, 0, 1), (1, 0, 1, 0)}
    require(
        set(profiles.values()) == expected,
        "A released stock has a different source dependence",
    )
    # Replay bounds the varying addresses. Every other released stock is a constant.
    signatures = [*sorted(expected), *((v,) * 4 for v in range(3))]
    for u in signatures:
        require(
            Counter((u[0], u[3])) == Counter((u[1], u[2])), "One-site marginal differs"
        )
        for v in signatures:
            opposing = [int({a, b} == {0, 2}) for a, b in zip(u, v, strict=True)]
            require(
                opposing[0] + opposing[3] == opposing[1] + opposing[2],
                "A common rearrangement can create a connected opposing bond",
            )
    return {
        "source_dependent_released_loads_by_word": profiles,
        "origin_profiles": signatures,
        "arbitrary_one_site_profile_checks": len(signatures),
        "opposing_bond_ordered_profile_checks": len(signatures) ** 2,
        "scope": "Any source-independent permutation of released stocks, any common sequence of such realized permutations, and arbitrary fixed coefficients on local site functions and opposing-load bonds at each stage. Source-dependent routing, number conversion and other pair energies require separate tests.",
    }


def staged_transport(histories, owners, donors, initial):
    """Two complete exchange and return strokes at fixed enrollment on held replicas."""
    sites = [*owners, *donors]
    rank = 0 if initial else None
    reports = {}
    for word in WORDS:
        history = histories[word]
        starting = {o: history(o)[0 if initial else 1] for o in sites}
        incident = sorted(
            {tuple(sorted((o, e[1]))) for o in sites for e in history(o)[2]}
        )
        for o, d in zip(owners, donors, strict=True):
            require(
                tuple(sorted((o, d))) in incident,
                "Displacement requires a declined link",
            )
        external = {
            p: history(p)[0 if initial else 1]
            for edge in incident
            for p in edge
            if p not in sites
        }
        word_report = {}
        for order in ((0, 1), (1, 0)):
            readings = {}
            for model in ("site", "bond"):
                local = dict(starting)
                reserve = MAX_WEIGHT // 2
                pointer = reserve
                trajectory = [pointer]
                middle = None
                for position, index in enumerate((*order, *reversed(order)), 1):
                    pair = (owners[index], donors[index])
                    ordered = [*pair, *(s for s in sites if s not in pair)]
                    energy = instrument(history, ordered, rank)
                    loads = tuple(local[s] for s in ordered)
                    updated, pointer = step(loads, pointer, "swap", energy, model)
                    require(
                        updated == (loads[1], loads[0], *loads[2:]),
                        "Work reservoir clipped stroke",
                    )
                    local.update(zip(ordered, updated, strict=True))
                    trajectory.append(pointer)
                    if position == 2:
                        middle = dict(local)
                require(
                    local == starting and pointer == reserve,
                    "Load or weight failed to return",
                )
                left = external | starting
                right = external | middle
                bond_loss = {
                    e: int({left[e[0]], left[e[1]]} == {0, 2})
                    - int({right[e[0]], right[e[1]]} == {0, 2})
                    for e in incident
                }
                if model == "bond":
                    require(
                        sum(bond_loss.values()) == trajectory[2] - reserve,
                        "Independent boundary work fails",
                    )
                readings[model] = {
                    "weight_path_half_gaps": trajectory,
                    "outward_work_on_material_gaps": str(
                        Fraction(reserve - trajectory[2], 2)
                    ),
                }
            readings["incident_bonds_and_creation_of_opposing_pair"] = [
                [*e, -n] for e, n in bond_loss.items()
            ]
            word_report["".join(map(str, order))] = readings
        reports[word] = word_report
    outcome = {}
    for order in ("01", "10"):
        outcome[order] = {
            model: summaries(
                [
                    Fraction(reports[w][order][model]["outward_work_on_material_gaps"])
                    for w in WORDS
                ]
            )
            for model in ("site", "bond")
        }
    return {"forward_and_return_readings": reports, "comparison": outcome}


def run(cache):
    spec = json.loads(SOURCE.read_bytes())
    reader, used = level13_rows(
        cache, cache / "manifest.json", V3.parent / "reciprocal_seam_history/coupled_v2/level13-material-identity.json"
    )
    for word in WORDS:
        initial = dict(zip(spec["source_sites"], spec["arm_inputs"][word], strict=True))
        native = json.loads(json.dumps(replay(reader, initial)))
        require(
            all(native[k] == spec["arms"][word][k] for k in native),
            "Source perturbation differs from its archived causal replay",
        )
    histories = {w: history_in_arm(reader, spec, w) for w in WORDS}
    owners = spec["meter_sites"]
    donors = [
        next(e[1] for e in histories["11"](o)[2] if e[4] == 1 and e[2] == 0)
        for o in owners
    ]
    require(
        len(set([*owners, *donors])) == 4,
        "Source endpoints lack distinct birth partners",
    )
    return {
        "level": 13,
        "law": spec["law"],
        "archived_word": "11",
        "shard_sha256": used,
        "material_receipt_sha256": sha256(SOURCE.read_bytes()).hexdigest(),
        "words": list(WORDS),
        "receiving_source_sites": owners,
        "native_birth_donors": donors,
        "native_inventory_current": transfer_covariance(spec, histories),
        "common_terminal_rearrangements": rearrangement_theorem(spec, histories),
        "held_initial_stock_swaps": staged_transport(histories, owners, donors, True),
        "settled_stock_swaps": staged_transport(histories, owners, donors, False),
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("cache", type=Path)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    rendered = json.dumps(run(args.cache), indent=2, allow_nan=False) + "\n"
    if args.verify:
        require(
            RESULT.read_text() == rendered, "Level 13 strain/transport receipt differs"
        )
        print(
            "Verified native flux covariance, all released-load profiles and both reversible exchange orders."
        )
    else:
        print(rendered, end="")
