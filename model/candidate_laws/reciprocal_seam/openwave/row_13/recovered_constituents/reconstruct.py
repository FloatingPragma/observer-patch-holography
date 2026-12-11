"""Test grouping from signal records and independent colourless daughter preparations."""

import argparse
from fractions import Fraction
from hashlib import sha256
from itertools import combinations, permutations
import json
from pathlib import Path

import numpy as np

from ....particles.standard_model.quark_channels import sheet
from ..released_field.complete_sphere import (
    MANIFESTS,
    Meter,
    enrollment,
    quadratics,
    require,
    supports,
)
from ..released_field.hole_stars import quadratic
from .measure import HERE, run_electric


def matchings(items):
    if not items:
        yield ()
        return
    for i, b in enumerate(items[1:], 1):
        for tail in matchings(items[1:i] + items[i + 1 :]):
            yield ((items[0], b), *tail)


def colour():
    eps = np.zeros((3, 3, 3), dtype=int)
    for w in permutations(range(3)):
        eps[w] = (-1) ** sum(a > b for a, b in combinations(w, 2))
    signal = np.einsum("abc,ade,bfg,chi->defghi", eps, eps, eps, eps)
    norm = int(np.vdot(signal, signal))
    require(norm == 48, "Source norm")
    odd, complete, daughter = {}, {}, {}
    for a, b in combinations(range(6), 2):
        edge = signal - signal.swapaxes(a, b)
        odd[f"{a},{b}"] = str(Fraction(int(np.vdot(edge, edge)), 4 * norm))
    for matching in matchings(list(range(6))):
        edge = signal.copy()
        for a, b in matching:
            edge = edge - edge.swapaxes(a, b)
        complete[str(matching)] = str(Fraction(int(np.vdot(edge, edge)), 64 * norm))
    for choice in combinations(range(1, 6), 2):
        left = (0, *choice)
        right = tuple(i for i in range(6) if i not in left)
        overlap = int(
            eps.ravel() @ signal.transpose(left + right).reshape(27, 27) @ eps.ravel()
        )
        daughter[str(left)] = str(Fraction(overlap**2, 36 * norm))
    gates, _, centre, centre_error = sheet()
    embedding = eps.reshape(3, 9).T / np.sqrt(2)
    errors = []
    for gate in gates:
        u = gate[:3, :3]
        errors.append(
            float(
                np.linalg.norm(
                    np.kron(u, u) @ embedding
                    - embedding @ (np.linalg.det(u) * u.conj()),
                    2,
                )
            )
        )
    actual = centre[:3, :3]
    phase_error = np.linalg.norm(
        np.kron(actual, actual) @ embedding - np.exp(4j * np.pi / 3) * embedding, 2
    )
    require(
        max(errors) < 1e-12 and phase_error <= 2 * centre_error + 1e-12,
        "Native comparison gates on both retained tips",
    )
    # A pair in an independent group has uniformly mixed single-colour marginals.
    reference_odd = Fraction(3, 9)
    require(list(odd.values()).count("1") == 3, "Unique matching")
    require(
        list(complete.values()).count("1") == 1, "Exactly one certain full matching"
    )
    return {
        "resolved_single_swaps": odd,
        "all_candidate_matchings": complete,
        "two_independent_triplet_singlets": daughter,
        "cross_pair_if_separate_mothers": str(reference_odd),
        "twelve_native_port_covariance_error_below": 1e-12,
        "two_tip_native_centre_phase_error": round(float(phase_error), 12),
        "single_tip_native_centre_error_bound": round(float(centre_error), 12),
    }


def lowest_triplet(m, candidates, spectator):
    if not len(candidates):
        return None
    values = (
        quadratics(m.rounded, candidates, [1, 1, 1])
        + 9 * m.rounded[spectator, spectator]
        - 6 * m.rounded[candidates, spectator].sum(axis=1)
    )
    low = int(values.min())
    # Six raw thirds in absolute value give at most eighteen scaled units of error.
    return min(
        (
            quadratic(m, [*candidates[i], spectator], [1, 1, 1, -3]),
            tuple(map(int, candidates[i])),
        )
        for i in np.flatnonzero(values <= low + 36)
    )


def daughter_trial(graph, m, centres, original, spectator, small_shapes):
    shells = {c: {c, *graph[c]} for c in centres}
    fixed = set(centres) - set(original)
    parked = set().union(*(shells[c] for c in fixed))
    choices = {"separated": [], "two_connected_daughters": []}
    # One of the three original cells becomes an intact neutral singlet. All
    # other original cells outside the candidate and the spectator remain fixed.
    for c in original:
        star = shells[c]
        neighbourhood = star | set().union(*(graph[x].keys() for x in star))
        available = set(graph) - parked - neighbourhood
        if spectator is None:
            for other in set(original) - {c}:
                if shells[other] <= available:
                    entry = (Fraction(1, 6), c, tuple(sorted(graph[other])), other)
                    for vals in choices.values():
                        vals.append(entry)
        elif spectator in available:
            possible = np.array(
                list(combinations(sorted(available - {spectator}), 3)), dtype=int
            ).reshape(-1, 3)
            connected = np.array(
                [
                    tuple(sorted(s - {spectator}))
                    for s in small_shapes[spectator]
                    if s <= available
                ],
                dtype=int,
            ).reshape(-1, 3)
            for key, batch in (
                ("separated", possible),
                ("two_connected_daughters", connected),
            ):
                minimum = lowest_triplet(m, batch, spectator)
                if minimum is not None:
                    vals, tips = minimum
                    choices[key].append((vals, c, tips, spectator))
    result = {}
    for name, entries in choices.items():
        if not entries:
            result[name] = None
            continue
        val, c, tips, weak = min(entries)
        total = val + Fraction(len(fixed) + 1, 6)
        if spectator is None:
            require(
                total == Fraction(len(centres) - 1, 6),
                "Neutral daughter saturates global floor",
            )
        colour_sites = tuple(
            sorted([*(a for i in fixed for a in graph[i]), *graph[c], *tips])
        )
        weak_sites = tuple(sorted([*fixed, c, weak]))
        require(
            total == m.work((colour_sites, weak_sites)),
            "Independent full daughter work",
        )
        result[name] = {
            "absolute_work": str(total),
            "intact_centre": c,
            "other_weak": weak,
            "other_colour_tips": tips,
        }
    return result


def run(archive):
    graph = enrollment(archive)
    m = Meter(graph)
    base = json.loads((HERE / "readings.json").read_bytes())
    all_four = [frozenset(map(int, a)) for a in supports(graph, 4)[4]]
    small_shapes = {i: [s for s in all_four if i in s] for i in graph}
    output = {}
    for order, pack in base["packings"].items():
        centres = pack["centres"]
        local = []
        for c in centres:
            for a, b in combinations(sorted(graph[c]), 2):
                common = set(graph[a]) & set(graph[b])
                require(common == {c}, "Pair does not recover a unique centre")
                (third,) = set(graph[c]) - {a, b}
                local.append([a, b, c, third])
        reduced = run_electric(graph, m, order == "decreasing", apertures_only=True)[
            "comparisons"
        ]
        reports = {}
        for kind, arms in pack["comparisons"].items():
            tables = {}
            for key, criteria in arms.items():
                s = None if key == "neutral" else int(key)
                choices = {}
                records = {}
                for metric, table in (criteria | reduced[kind][key]).items():
                    source = table["joined"]
                    original = tuple(source["mothers"])
                    if original not in choices:
                        choices[original] = daughter_trial(
                            graph, m, centres, original, s, small_shapes
                        )
                    trials = {}
                    for cluster, trial in choices[original].items():
                        if trial is not None:
                            gap = Fraction(trial["absolute_work"]) - Fraction(
                                source["absolute_work"]
                            )
                            trials[cluster] = {
                                **trial,
                                "trial_minus_joined": str(gap),
                                "decimal": round(float(gap), 10),
                            }
                        else:
                            trials[cluster] = None
                    records[metric] = {
                        "joined_source_mothers": original,
                        "joined_work": source["absolute_work"],
                        "trials": trials,
                    }
                tables[key] = {
                    "pair_and_common_observer": reduced[kind][key][
                        "pair_and_common_observer"
                    ],
                    "daughter_tests": records,
                }
            reports[kind] = tables
        output[order] = {
            "pair_common_observer_and_third_tip": local,
            "comparisons": reports,
        }
    return {
        "release": base["release"],
        "level1_manifest_sha256": MANIFESTS["level1"],
        "followup_protocol_sha256": sha256(
            (HERE / "RECONSTRUCTION.md").read_bytes()
        ).hexdigest(),
        "colour": colour(),
        "packings": output,
    }


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--archive", type=Path, required=True)
    cli.add_argument("--write", action="store_true")
    args = cli.parse_args()
    result = json.loads(json.dumps(run(args.archive)))
    dest = HERE / "reconstruction.json"
    if args.write:
        dest.write_text(json.dumps(result, indent=2) + "\n")
    else:
        require(result == json.loads(dest.read_bytes()), "Reconstruction changed")
    for order, pack in result["packings"].items():
        for kind, cases in pack["comparisons"].items():
            gaps = [
                case["pair_and_common_observer"]["decimal"] for case in cases.values()
            ]
            print(
                order,
                kind,
                "pair and common observer",
                min(gaps),
                max(gaps),
                sum(g > 0 for g in gaps),
                "positive",
            )
            for metric in (
                "star_envelopes",
                "remaining_material",
                "pair_and_common_observer",
            ):
                for branch in ("two_connected_daughters", "separated"):
                    vals = [
                        case["daughter_tests"][metric]["trials"][branch]
                        for case in cases.values()
                    ]
                    got = [v["decimal"] for v in vals if v is not None]
                    print(
                        order,
                        kind,
                        metric,
                        branch,
                        len(got),
                        min(got, default=None),
                        max(got, default=None),
                        sum(n < 0 for n in got),
                        "lower",
                    )
