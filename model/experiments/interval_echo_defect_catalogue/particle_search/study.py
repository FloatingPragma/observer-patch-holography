"""Compare elementary-particle hypotheses with finite observer records."""

import argparse
from bisect import bisect_left, bisect_right
from collections import Counter, defaultdict
from fractions import Fraction as Q
from hashlib import sha256
from itertools import combinations, product
import json
from math import asin, atan2, comb, factorial, hypot, log, sqrt
import os
from pathlib import Path
import subprocess
import sys


HERE = Path(__file__).resolve().parent
RER = HERE.parents[3]
CENSUS = HERE.parent / "catalogue.json"
ANCHOR = (
    RER
    / "model/candidate_laws/interval_echo/openwave/electron_field/lepton_family/arrival_spin/anchor_spectrum.json"
)
GATE = (
    RER
    / "model/candidate_laws/interval_echo/openwave/row_11_spectrum/conjugate_flight/measure.py"
)
BANDS = (
    RER
    / "model/candidate_laws/interval_echo/openwave/row_11_spectrum/mobile_bound/results.json"
)
WALL = (
    RER
    / "model/candidate_laws/interval_echo/openwave/quark_winding/written_junction/field.json"
)
DICTIONARY = RER / "code/defect_particle_classes/results.json"
SHORTLIST = HERE / "elementary_candidates.json"
COLOUR_MULTIPLICITIES = WALL.with_name("multiplicity.json")
BELT = WALL.parents[1] / "belt_walls"
INTACT_COLOUR = BELT / "intact.json"
WALL_TURN = BELT / "multiplets.json"
NEUTRAL_GUIDE = RER / "model/candidate_laws/interval_echo/openwave/submission_preparation/row_09/full_band/results.json"
PHOTON = (
    RER
    / "model/candidate_laws/interval_echo/openwave/photon_identity/quantum_transfer/results.json"
)
SCALAR = (
    RER / "model/experiments/interval_echo_gauge/scalar_grammar/shell_line/results.json"
)
SHARED_RECOIL = HERE / "shared_recoil.json"
PORT_RESOLUTION = HERE / "port_resolution.json"
GUIDE_COINCIDENCES = HERE / "guide_coincidences.json"


def wall_multiplets(intact, turn):
    """Keep the spatial rotation and the possible internal multiplicity distinct."""
    step = turn["fifth_turn_permutation"]
    full = list(range(len(step)))
    for _ in range(5):
        full = [step[i] for i in full]
    assert full == list(range(12)) and turn["native_pi_swap_operator_error"] == 0
    bounds = {}
    for n in ("3", "4"):
        proof = intact[n]["exact_colour_certificate"]
        copies, rank = proof["spatial_irrep_copies"], proof["krylov_rank"]
        bound = 1 + copies - rank
        assert proof["prime"] == 1009 and 1 <= rank <= copies
        assert bound == proof["maximum_same_energy_spatial_multiplicity"] < 3
        bright = turn["cases"][n]
        assert (
            bright["full_turn_source_bright_x"] == 1
            and bright["spinor_control_bright_x"] == 0
        )
        bounds[n] = dict(
            spatial_copies=copies,
            certified_distinct_energies=rank,
            maximum_same_energy_spatial_multiplicity=bound,
        )
    return dict(
        intact_cell=bounds,
        single_exchange_pulses_per_full_turn=5 * len(turn["fifth_turn_swaps"]),
        ideal_return_bright=1,
        spinor_comparison_bright=0,
    )


def neutral_comparisons(guide):
    """Reduce the signal and control intervals on both powered guides per original launch."""
    lower, omitted, energies = [], [], {}
    for n, panel in guide["lengths"].items():
        assert panel["ordinary_mode_energy"] < panel["ordinary_energy_cutoff"]
        energies[n] = panel["ordinary_mode_energy"]
        settings = set()
        for row in panel["cases"]:
            settings.add((row["mouth_dimers"], row["periods_per_dimer"], row["bath"]))
            for label, results in row["readouts"].items():
                bank = results["arms"]
                assert all(
                    v["complete_original_launches"] == guide["shots_per_arm"]
                    for v in bank.values()
                )
                live = bank["excited_parent"]["full_band_light_interval"][0]
                background = max(
                    bank[k]["full_band_light_interval"][1]
                    for k in ("cold_parent", "cut_restored_at_detector")
                )
                excess = live - background
                assert abs(excess - results["hot_minus_largest_control_lower"]) < 1e-15
                if label == "parent_only":
                    per_start = (
                        excess / 2 - 2 * guide["per_herald_sign_probability_allowance"]
                    )
                    assert (
                        abs(
                            per_start
                            - results["lower_per_original_rail_and_exchange_launch"]
                        )
                        < 1e-15
                    )
                    lower.append(per_start)
                else:
                    assert label == "omitted_parent"
                    omitted.append(excess)
        assert len(settings) == len(panel["cases"]) == 8
    assert set(energies) == {"23", "45"} and len(lower) == len(omitted) == 16
    assert min(lower) == guide["minimum_heralded_excess"] > 0
    assert max(omitted) == guide["largest_omitted_parent_lower"] <= 0
    return dict(
        comparisons=len(lower),
        minimum_excess_per_original_launch=min(lower),
        largest_lower_excess_without_parent=max(omitted),
        mode_energies=energies,
        flavour_tags=[],
        simultaneous_count_confidence=guide["simultaneous_count_confidence"],
    )


def photon_receiver(study):
    """Read the remote path and clock conditioned on the local source pointer."""
    board = next(b for b in study["boards"] if b["side"] == 4)
    signs = ((0, 0), (1, -1), (0, 0), (-1, 1))
    outputs = []
    for panel in board["two_time_local_receiver"]:
        scores = []
        variances = []
        heralds = []
        for source in panel["source_angle_clock_counts_by_winding"]:
            assert (
                sum(sum(sum(c) for c in paths) for paths in source)
                == panel["enrollments_per_winding"]
            )
            selected = source[0]
            n = sum(map(sum, selected))
            bins = [
                (s, k)
                for sp, cp in zip(signs, selected, strict=True)
                for s, k in zip(sp, cp, strict=True)
            ]
            mean = sum(s * k for s, k in bins) / n
            second = sum(s * s * k for s, k in bins) / n
            scores.append(mean)
            variances.append((second - mean**2) / (n - 1))
            heralds.append(n)
        outputs.append(
            dict(
                wait=panel["early_time"],
                separation=panel["separation_in_field_time"],
                enrollments_per_sign=panel["enrollments_per_winding"],
                source_clicks=heralds,
                positive_minus_negative=scores[0] - scores[1],
                standard_error=sqrt(sum(variances)),
            )
        )
    return outputs


def held_scalar_line(study):
    """Antisymmetrize joint receiver quadratures and divide by the measured reference."""
    panel = next(p for p in study["lines"] if p["name"] == "held")
    shots = study["shots"]
    ref = panel["reference_raw"]
    assert sum(b[-1] for b in ref) == shots
    reference_clicks = sum(n for i, j, k, n in ref if i == j == k == 2)

    def sign(address, target):
        return int(address == target) - int(address == 2)

    signals = [0j, 0j]
    for fair, left, right, axes, counts, _ in panel["shots_by_setting"]:
        assert sum(b[-1] for b in counts) == shots
        term = sum(
            n * sign(i, left) * sign(j, right) * sign(k, 0) * (1, -1, 0)[coin]
            for i, j, k, coin, n in counts
        )
        orientation = 1 if left == 0 else -1
        signals[fair] += (
            orientation * 1j ** axes.count("Y") * term / (8 * reference_clicks)
        )
    return dict(
        shots_per_setting=shots,
        reference_clicks=reference_clicks,
        measured=[signals[0].real, signals[0].imag],
        fair_gain_control=[signals[1].real, signals[1].imag],
        supplied_interaction=panel["prediction"],
    )


def signed_endpoint_screen(held, candidates):
    """Normalize independently counted endpoint phases to both signs of a whole unit."""
    shots = held["shots"]
    samples = held["samples"]
    components = 2 * len(samples)
    score_error = sqrt(2 * log(2 * components / 0.01) / shots)
    phases = {}
    for name, sample in samples.items():
        banks = [sample["counts"][axis] for axis in ("x", "y")]
        assert all(
            len(bank) == 4 and sum(bank) == shots and min(bank) >= 0 for bank in banks
        )
        x, y = [(bank[0] - bank[1]) / shots for bank in banks]
        amplitude = hypot(x, y)
        if amplitude <= sqrt(2) * score_error:
            raise ValueError(f"The {name} receiver counts do not resolve a phase.")
        radius = asin(sqrt(2) * score_error / amplitude)
        phase = atan2(y, x)
        phases[name] = (phase - radius, phase + radius)

    rows = {}
    for name, shift in [("negative", "1"), ("positive", "-2")]:
        intervals = []
        for sign in (1, -1):
            unit = phases[f"unit_{sign}"]
            assert unit[0] * unit[1] > 0
            ratios = [a / b for a, b in product(phases[f"{shift}_{sign}"], unit)]
            intervals.append([min(ratios), max(ratios)])
        lower = max(x[0] for x in intervals)
        upper = min(x[1] for x in intervals)
        assert lower <= upper
        compatible = []
        for candidate in candidates:
            label = candidate["SM_target_charge_in_e"].replace("−", "-")
            charges = [Q(1), Q(-1)] if label == "±1" else [Q(label)]
            if any(lower <= q <= upper for q in charges):
                compatible.append(candidate["id"])
        rows[name] = dict(
            per_probe_sign=intervals,
            common_interval=[lower, upper],
            compatible_particle_targets=compatible,
        )
    return dict(
        shots_per_quadrature=shots,
        simultaneous_coverage_at_least=0.99,
        endpoints=rows,
        scope="Signed material field response in units of an independently transported whole load. Opposite endpoints reverse the sign. Identifying this unit with electric charge remains a premise.",
    )


def screen_current_dictionary(dictionary, candidates):
    """Apply signed charge, colour triality and active weak-current tests to all masks."""
    patterns = []
    for row in dictionary["patterns"]:
        mask = row["mask"]
        colour = (mask & 7).bit_count()
        weak = (mask >> 3).bit_count()
        t3 = Q(((mask >> 3) & 1) - ((mask >> 4) & 1), 2)
        hypercharge = Q(weak, 2) - Q(colour, 3)
        charge = t3 + hypercharge
        assert (charge, t3, hypercharge) == tuple(Q(row[k]) for k in ("Q", "T3", "Y"))
        patterns.append((mask, charge, colour % 3, t3))
    assert sorted(p[0] for p in patterns) == list(range(32))
    fermions = {}
    for candidate in candidates:
        if candidate["SM_target_spin"] != "1/2":
            continue
        name = candidate["id"]
        charge = Q(candidate["SM_target_charge_in_e"].replace("−", "-"))
        coloured = charge.denominator == 3
        active_neutral = charge == 0
        partners = {}
        for label, sign in [("particle", 1), ("conjugate", -1)]:
            triality = sign % 3 if coloured else 0
            partners[label] = [
                mask
                for mask, q, k, t3 in patterns
                if q == sign * charge
                and k == triality
                and (not active_neutral or t3 == Q(sign, 2))
            ]
        fermions[name] = partners
    used = {
        mask
        for partners in fermions.values()
        for masks in partners.values()
        for mask in masks
    }
    classes = dictionary["class_table"]
    return dict(
        fermion_masks=fermions,
        neutral_weak_singlet_masks=sorted(set(range(32)) - used),
        bosons_by_centre_class={
            k: v["bosons"] for k, v in classes.items() if v["bosons"]
        },
        scope="Conditional five-mode occupation dictionary for one generation. These charge and current measurements preserve the three-way generation ties. The two remaining neutral singlets have no active charged-current tag.",
    )


def uncertainty_box(values, radii):
    return [
        (Q(str(v)) - Q(str(s)), Q(str(v)) + Q(str(s)))
        for v, s in zip(values, radii, strict=True)
    ]


def gap_ratio(x):
    return (x[2] - x[0]) / (x[1] - x[0])


def range_at_corners(fn, *boxes):
    vals = [fn(xs) for xs in product(*boxes)]
    return [float(min(vals)), float(max(vals))]


def ring_envelopes(n, kappa):
    """All closed ternary words. Aggregate additive lower/upper bounds by inventory."""
    total = defaultdict(lambda: [0, 2**31, -1])
    for first in range(3):
        # Last load and observed numbers of holes and double occupations.
        paths = {(first, int(first == 0), int(first == 2)): [1, 0, 0]}
        for _ in range(1, n):
            following = defaultdict(lambda: [0, 2**31, -1])
            for (last, holes, doubles), (count, lo, hi) in paths.items():
                for nxt in range(3):
                    key = (nxt, holes + (nxt == 0), doubles + (nxt == 2))
                    cost = kappa * (last - nxt) ** 2
                    row = following[key]
                    row[0] += count
                    row[1] = min(row[1], lo + cost)
                    row[2] = max(row[2], hi + cost + (last != nxt))
            paths = following
        for (last, holes, doubles), (count, lo, hi) in paths.items():
            if holes - doubles != 1:
                continue
            cost = kappa * (last - first) ** 2
            row = total[holes, doubles]
            row[0] += count
            row[1] = min(row[1], lo + cost)
            row[2] = max(row[2], hi + cost + (last != first))
    for (h, d), (count, _, _) in total.items():
        assert count == factorial(n) // (
            factorial(h) * factorial(d) * factorial(n - h - d)
        )
    return total


def scan_levels(levels, target, windows):
    """Levels are exact doubled energies. Count every distinct ordered-by-energy triple."""
    values = sorted(set(levels))
    counts = Counter()
    best = None
    for i, a in enumerate(values[:-2]):
        for j in range(i + 1, len(values) - 1):
            difference = values[j] - a
            for kind, (low, high) in windows.items():
                # Integer thresholds avoid rounding at the band endpoints.
                lo = (
                    a
                    + (low.numerator * difference + low.denominator - 1)
                    // low.denominator
                )
                hi = a + (high.numerator * difference) // high.denominator
                counts[kind] += (
                    bisect_right(values, hi, j + 1) - bisect_left(values, lo, j + 1)
                    if lo <= hi
                    else 0
                )
            threshold = (
                a
                + (target.numerator * difference + target.denominator - 1)
                // target.denominator
            )
            ix = bisect_left(values, threshold, j + 1)
            for k in (ix - 1, ix):
                if j < k < len(values):
                    error = abs(Q(values[k] - a, difference) - target)
                    candidate = (error, a, values[j], values[k])
                    if best is None or candidate < best:
                        best = candidate
    summary = {
        "distinct_levels": len(values),
        "possible_distinct_energy_triples": comb(len(values), 3),
        "matches": {k: counts[k] for k in windows},
    }
    if best:
        summary.update(
            best_energies=[float(Q(v, 2)) for v in best[1:]],
            best_relative_spacing_error=float(best[0] / target),
        )
    return summary


def study():
    census = json.loads(CENSUS.read_bytes())
    family = json.loads(ANCHOR.read_bytes())["comparison"]
    native = census["candidate_comparisons"]["moving_patterns"]
    measured = [Q(str(v)) for v in family["measured"]]
    physical = uncertainty_box(family["measured"], family["reported_uncertainty"])
    E = [Q(str(row["rest"])) for row in native]
    observed = uncertainty_box(
        [r["rest"] for r in native], [r["rest_radius_99"] for r in native]
    )
    physical_corners = [gap_ratio(vals) for vals in product(*physical)]
    target = gap_ratio(measured)
    windows = {
        "one_percent_relative": (target * Q(99, 100), target * Q(101, 100)),
        "reported_mass_error_box": (min(physical_corners), max(physical_corners)),
    }
    predictions = {}
    names = ["electron", "muon", "tau"]
    for i, j in combinations(range(3), 2):
        k = 3 - i - j

        def forecast(v):
            a, b, h, mi, mj = v
            return mi + (h - a) * (mj - mi) / (b - a)

        predictions[names[k]] = {
            "anchors": [names[i], names[j]],
            "native_prediction_MeV": float(
                forecast((E[i], E[j], E[k], measured[i], measured[j]))
            ),
            "propagated_interval_MeV": range_at_corners(
                forecast,
                observed[i],
                observed[j],
                observed[k],
                physical[i],
                physical[j],
            ),
            "measured_MeV": float(measured[k]),
            "reported_measurement_interval_MeV": list(map(float, physical[k])),
        }
    words = census["shapes"]
    sectors = defaultdict(set)
    all_levels = set()
    protected = set()
    for word, _, cost, unlike, escapes in words:
        level = 16 * cost + unlike
        all_levels.add(level)
        sectors[tuple(word.count(str(i)) for i in range(3))].add(level)
        if escapes == 0:
            protected.add(level)
    static = scan_levels(all_levels, target, windows)
    scans = [scan_levels(levels, target, windows) for levels in sectors.values()]
    static["same_inventory"] = {
        "inventories": len(scans),
        "possible_distinct_energy_triples": sum(
            t["possible_distinct_energy_triples"] for t in scans
        ),
        "matches": {k: sum(t["matches"][k] for t in scans) for k in windows},
    }
    static["exchange_protected_only"] = scan_levels(protected, target, windows)
    static["counts_scope"] = (
        "Unweighted counts of distinct energy triples, with the same-inventory tally summed separately within each conserved triple. These are selection multiplicities under an explicit enumeration."
    )
    enclosures = {}
    for kappa in (8, 4):
        rows = ring_envelopes(15, kappa)
        lower = min(v[1] for v in rows.values())
        upper = max(v[2] for v in rows.values())
        enclosures[str(kappa)] = {
            "units": "guide exchange energy relative to unit filling",
            "all_words": sum(v[0] for v in rows.values()),
            "any_eigenvalue": [lower, upper],
            "max_heavy_light_ratio": float(Q(upper, lower)),
            "inventories": {
                f"{h} holes, {d} excesses": {
                    "words": count,
                    "energy_enclosure": [lo, hi],
                }
                for (h, d), (count, lo, hi) in sorted(rows.items())
            },
        }
    native_box = range_at_corners(gap_ratio, *observed)
    assert native_box[1] < min(physical_corners)
    assert all(
        enclosures[k]["max_heavy_light_ratio"] < float(physical[1][0] / physical[0][1])
        for k in enclosures
    )
    shortlist = json.loads(SHORTLIST.read_bytes())
    candidates = shortlist["candidates"]
    groups = shortlist["group_tests"]
    assert sorted(p["id"] for p in candidates) == sorted(
        member for group in groups.values() for member in group["members"]
    )
    group_receipts = []
    for group, settings in groups.items():
        assert (HERE / group / "README.md").is_file()
        group_receipts.append(HERE / group / "results.json")
        group_receipts.extend(HERE / t["receipt"] for t in settings.get("additional_tests", []))
    depth = json.loads(PORT_RESOLUTION.read_bytes())
    guide = json.loads(GUIDE_COINCIDENCES.read_bytes())
    recoil = json.loads(SHARED_RECOIL.read_bytes())
    multiplicity = json.loads(COLOUR_MULTIPLICITIES.read_bytes())
    colour_blocks = {}
    for law, sections in multiplicity["laws"].items():
        blocks = [
            v
            for section in sections
            for k, v in section.items()
            if k in ("ring", "reservoir")
        ]
        assert all(b["distinct_energies_at_least"] == b["dimension"] for b in blocks)
        colour_blocks[law] = {
            "certified_simple_blocks": len(blocks),
            "largest_dimension": max(b["dimension"] for b in blocks),
        }
    return dict(
        scope="Elementary-particle comparison on named preparations. Fractional-source counts, conditional current classes and charged-lepton energy tests each retain their own apparatus and calibration.",
        inputs_sha256={
            str(p.relative_to(RER)): sha256(p.read_bytes()).hexdigest()
            for p in (
                CENSUS,
                ANCHOR,
                BANDS,
                GATE,
                WALL,
                DICTIONARY,
                SHORTLIST,
                COLOUR_MULTIPLICITIES,
                INTACT_COLOUR,
                WALL_TURN,
                NEUTRAL_GUIDE,
                PHOTON,
                SCALAR,
                SHARED_RECOIL,
                PORT_RESOLUTION,
                GUIDE_COINCIDENCES,
                *group_receipts,
            )
        },
        signed_endpoints=signed_endpoint_screen(
            json.loads(WALL.read_bytes())["held"], candidates
        ),
        current_dictionary=screen_current_dictionary(
            json.loads(DICTIONARY.read_bytes()), candidates
        ),
        photon_two_pointer_counts=photon_receiver(json.loads(PHOTON.read_bytes())),
        colour_spectrum_at_fixed_inventory=colour_blocks,
        wall_rotations_and_internal_colour=wall_multiplets(
            json.loads(INTACT_COLOUR.read_bytes()), json.loads(WALL_TURN.read_bytes())
        ),
        neutral_guide_with_and_without_parent=neutral_comparisons(
            json.loads(NEUTRAL_GUIDE.read_bytes())
        ),
        scalar_held_counts=held_scalar_line(json.loads(SCALAR.read_bytes())),
        common_recoil_energy_zero=recoil["pair_comparisons_by_kappa"],
        recoil_positive_control=recoil["compiled_positive_control"],
        port_readout_classes={
            "all": [row["record_classes"] for row in depth["by_width"]],
            "net_minus_one": [row["record_classes"] for row in depth["net_minus_one_by_width"]],
        },
        guide_coincidences=[
            {k: row[k] for k in (
                "exceptions", "opposite_rate_99_given_admission",
                "permuted_words_given_admission", "independent_neighbour_dipoles_given_admission",
            )}
            for row in guide["cases"] if row["contrast"] == 8
        ],
        PDG_source=family["pdg"],
        rest_energy_ratio=dict(
            native=float(gap_ratio(E)),
            native_error_box=native_box,
            PDG=float(target),
            PDG_reported_mass_error_box=list(
                map(float, (min(physical_corners), max(physical_corners)))
            ),
        ),
        each_mass_withheld=predictions,
        entire_negative_guide=enclosures,
        sharp_word_selection_control=static,
    )


def candidate_report(result):
    shortlist = json.loads((HERE / "elementary_candidates.json").read_bytes())
    rows = shortlist["candidates"]
    assert {p["id"] for p in rows} == {
        "u",
        "d",
        "s",
        "c",
        "b",
        "t",
        "e",
        "mu",
        "tau",
        "nue",
        "numu",
        "nutau",
        "gamma",
        "g",
        "W",
        "Z",
        "H",
    }
    assert len(rows) == 17 and len(shortlist["gluon_basis"]) == 8
    inventory = shortlist["sources"]
    for path in inventory.values():
        assert (RER / path).is_file(), path
    lines = [
        "# Which elementary particles do the defect records resemble?",
        "",
        "A particle assignment identifies a repeatable pattern in what observers measure on the same preparation. All 17 species identifications remain open on frozen Interval Echo. A single charge reading can come from several moving defects. A polarization-sensitive detector can respond even when a measurement and a replacement pulse carry the signal. Several internal preparations can share an effective particle name if the same construction reproduces its calibrated particle records. [Canonical candidate scorecard]("
        + os.path.relpath(RER / inventory["scorecard"], HERE)
        + ") · [Particle Data Group]("
        + shortlist["target_reference"]
        + ")",
        "",
        "## What the leading candidate in each group establishes",
        "",
        "| Group | Tested result | Measurement that would distinguish a particle |",
        "| --- | --- | --- |",
    ]
    for name, group in shortlist["group_tests"].items():
        lines.append(
            f"| [{group['title']}]({name}/README.md) | {group['finding']} | {group['deciding_readout']} |"
        )
    lines += [
        "",
        "The quark exclusion applies to the binary, sign-even material sector on the specified path. Other preparations can carry degrees of freedom that these detectors do not resolve. The Maxwell, fermion-ring and scalar-field experiments each specify their own source. Applying their results to a native defect requires a map that preserves its preparation, dynamics and receiver probabilities.",
        "",
        "## How many defects can observers distinguish?",
        "",
        "Prepare the same sharp ternary word on the 12-port cell in each of its 60 proper source orientations, with multiplicities. Hide the orientation from the receivers. Each receiver chooses ordered ports in its own chart and compares the complete simultaneous load histogram across launches. The number of different histogram collections depends on how many ports the receiver reads together.",
        "",
        "| Preparations | One port | Two ports | Three ports | Four ports |",
        "| --- | ---: | ---: | ---: | ---: |",
        "| All sharp shapes | " + " | ".join(f"{n:,}" for n in result["port_readout_classes"]["all"]) + " |",
        "| Net material charge −1 relative to unit filling | " + " | ".join(f"{n:,}" for n in result["port_readout_classes"]["net_minus_one"]) + " |",
        "",
        "For example, the preparations `221111111000` and `112111211000` both have three vacancies and two excesses. They are distinct even up to reflection and give identical results at every pair of ports. At ports (0, 2, 11), the pattern (2, 1, 2) appears on zero and two of the 60 orientations, respectively. Two charted receivers reproduce those counts. At three ports the full catalogue contains 114 indistinguishable mirror pairs. Four-port histograms distinguish every sharp shape on repeated preparations. The census concerns terminal load readings on this cell. Superpositions, statistical mixtures, motion and particle identities require their own experiments. [Complete classification and routed readings](port_resolution.json) · [Enumeration](port_resolution.py) · [Equal-record decision theorem](JointRecords.lean)",
        "",
        "## Could an electron-like signal involve several excitations?",
        "",
        "The native 15-port guide transports a vacancy, a trimer and a pentamer, each with net material charge −1. On an admitted launch choose a bond uniformly and ask whether its ends are a vacancy and an excess, in either order. A control permutes the same inventory uniformly. A second retains a vacancy with one or two independently positioned adjacent neutral pairs, requiring all sites to be distinct. Both controls match the full one-port histogram for their inventory and the source admission rate. Here are the opposite-load probabilities after 33,554,432 guide-clock units at contrast eight.",
        "",
        "| Exceptions on the guide | Native, given admission (simultaneous 99%) | Uniform permutation | Independent adjacent neutral pairs |",
        "| ---: | ---: | ---: | ---: |",
    ]
    for row in result["guide_coincidences"]:
        lo, hi = row["opposite_rate_99_given_admission"]
        lines.append(
            f"| {row['exceptions']} | {lo:.9f}–{hi:.9f} | {row['permuted_words_given_admission']} | {row['independent_neighbour_dipoles_given_admission']} |"
        )
    lines += [
        "",
        "Each bound uses the counts of intact translated cores. Every excess can contribute at most two opposite bonds. The receipt includes all refusals, unresolved load patterns, per-original-start rates and the changed-contrast control. These coincidences distinguish both bound sources from the two specified spectator preparations. The central-excess trimer gives positive exchange in its separate eight-port experiment. A physical electron assignment would have to reproduce its fermionic exchange. [Native binding and free flight](../../../candidate_laws/interval_echo/openwave/row_11_spectrum/mobile_bound/README.md) · [Coincidence bounds](guide_coincidences.json) · [Trimer exchange](../../../candidate_laws/interval_echo/openwave/row_11_spectrum/composite_exchange/README.md)",
        "",
        "On the separate eight-site spin ring, the charge-and-spin gate accepts about one in a thousand original starts. A complete site census finds additional neutral pairs on 8.154% of accepted arrivals. The distant spin remains entangled with its source in both subsets. A preparation that records and forgets the number of pairs reproduces every terminal load and spin probability. On fresh copies a disjoint bond read detects interference that this preparation erases. With exactly one extra pair, the opposite charge neighbors the marked site on 41.84% of arrivals. Random placement preserving its distance to the other like-sign defect gives 28.82%. The parked charged preparation gives 51.59%, and the unpumped host also fluctuates. [Spin, charge, bond and host records](charged_leptons/extra_pairs/README.md)",
        "",
        "A two-appointment test records the full three-defect word at the first accepted adjacent pair and resumes flight. After 149 more clock units, the entire pattern appears four sites away on 0.4947% of those starts (0.1650 per million original launches). Given the far pair and available spin port, the third defect agrees with its translated first position on 22.12% of arrivals. Pairing the measured endpoint distributions independently gives 18.41%. Independent pairs of simulated launches put a simultaneous 99% lower bound of 1.69 percentage points on the excess for both charge signs. The translated gate has a spin-reference Bell overlap of 0.4154. The records establish positional memory at this wait. Breakup and re-formation between readings remain possible, and the first measurement changes the subsequent flight. An electron mapping would connect electric charge, spin, fermionic exchange, weak response and the rest-and-recoil line on the same carrier. [Two-appointment receiver and controls](charged_leptons/extra_pairs/time_read.json)",
        "",
        "## Candidates by particle",
        "",
        "| Particle and conjugate | Closest candidate and apparatus | What observers can compare | Deciding measurement |",
        "| --- | --- | --- | --- |",
    ]
    for row in rows:
        links = " · ".join(
            f"[{k}]({os.path.relpath(RER / inventory[k], HERE)})"
            for k in row["sources"]
        )
        lines.append(
            f"| **{row['particle']}** · {row['partner']} | {row['best_guess']}. *{row['apparatus']}.* {row['scope']} | {row['observer_record']} | {row['distinguishing_readout']} {links} |"
        )
    lines += [
        "",
        "## Colour and conjugate components",
        "",
        shortlist["conjugates"],
        "",
        "The three flavour labels describe which charged lepton observers tag at production or detection. The three mass labels ν₁, ν₂ and ν₃ describe propagation of the same neutrino sector. On the 45-dimer guide, the measured wave numbers account for both resolved clock frequencies on a single dispersion curve. Assigning any one of the three mass labels to either harmonic would require a separate mass splitting at common momentum and flavour-sensitive interference across baselines. [Neutral emission and the spatial control](active_neutrinos/README.md) · [PDG mixing conventions](https://pdg.lbl.gov/2026/reviews/rpp2026-rev-neutrino-mixing.pdf)",
        "",
        "The following names select the corresponding charge or conjugate channel in the catalogue. Target electric charges use the Standard Model unit. The endpoint measurements use the independently transported material unit.",
        "",
        "| Channel | Target charge in e | Record and remaining identification |",
        "| --- | ---: | --- |",
    ]
    lines.extend(
        f"| {channel['label']} | {channel['charge']} | {channel['record']} |"
        for channel in shortlist["charge_channels"]
    )
    lines += [
        "",
        "In a chosen Gell-Mann basis the eight gluon candidates are the following traceless current directions. Normalization is conventional. Observable comparisons must use consistently calibrated colour frames or gauge-invariant combinations.",
        "",
        "| Component | Colour-current direction |",
        "| --- | --- |",
    ]
    lines.extend(
        f"| {symbol} | {definition} |"
        for symbol, definition in shortlist["gluon_basis"].items()
    )
    endpoint_search = result["signed_endpoints"]

    def interval(name):
        lo, hi = endpoint_search["endpoints"][name]["common_interval"]
        return f"[{lo:.6f}, {hi:.6f}]"

    lines += [
        "",
        "## Records and calibrations",
        "",
        f"Two signed probe settings give independent count histograms on a translated material wall and on an ordinary transported unit. Each quadrature has {endpoint_search['shots_per_quadrature']:,} original trials. Reconstructing the phases from the counts, carrying the uncertainty of the ordinary unit, and intersecting the two signed readings gives {interval('positive')} for the positive endpoint and {interval('negative')} for the negative endpoint, with at least 99% simultaneous coverage. If one transported material unit represents one elementary electric charge, the first interval admits up, charm and top, and the second admits down, strange and bottom. That identification requires an electromagnetic calibration on the same endpoint. The opposite endpoints give the conjugate hypotheses. [Receiver counts]("
        + os.path.relpath(WALL, HERE)
        + ")",
        "",
        "The colour test constrains what the fractional endpoints could be. Integer spectral certificates resolve every energy in six native blocks (up to dimension 562) and six blocks of the extension (up to 1,478). An exact colour triplet within any one such block would require a repeated energy. Colour spanning different sectors or an approximate symmetry would require its own observable test. [Finite multiplicity certificates]("
        + os.path.relpath(COLOUR_MULTIPLICITIES, HERE)
        + ")",
        "",
        "An observer can also rotate the isolated cell containing the wall. With three loads the 60 spatial irreducible copies occupy at least 60 energies. With four loads the corresponding numbers are 132 and 131. An independent colour triplet preserving energy and acting identically under spatial rotations would need three copies of one rotation representation at one energy. These bounds allow at most one and two, respectively. Composing the five measured port permutations takes 40 exchange pulses. The ideal interferometer returns bright probability one for both walls and zero for the spinor comparison. The fractional wall therefore supplies a charge-like ingredient. A quark assignment requires additional degrees of freedom with the right colour and spin records on that same object. [Integer colour certificate]("
        + os.path.relpath(INTACT_COLOUR, HERE)
        + ") · [Rotation and return instrument]("
        + os.path.relpath(WALL_TURN, HERE)
        + ")",
        "",
        "In the separate five-mode field dictionary the search enumerates all 32 occupation records and computes charge, colour triality and weak isospin for each. Each up-type target shares the same six compatible masks, as does each down-type target in its own sector. Each charged lepton has two, and each active neutrino has one, with the same multiplicities for their conjugates. Two additional neutral masks are weak singlets. Every generation tie survives these measurements. A central-flux read also groups the hypercharge, weak and colour gauge fields together in class zero. Distinguishing their propagating quanta requires measurements beyond a central flux. [Finite dictionary]("
        + os.path.relpath(DICTIONARY, HERE)
        + ")",
        "",
    ]
    lines += [
        f"The powered guide records a lower parent, balanced charge and one light absorbed mode. All {result['neutral_guide_with_and_without_parent']['comparisons']} settings give a positive lower excess over the cold-parent and disconnected controls. The smallest is {result['neutral_guide_with_and_without_parent']['minimum_excess_per_original_launch']:.5g} per original launch, including herald error. Omitting the parent read removes every positive lower bound. These detectors carry no charged-lepton flavour tag. The flavours νe, νμ and ντ label weak production or detection. The propagation labels ν1, ν2 and ν3 require independent oscillation phases across baselines and energies, together with an identified source and detector. The guide currently assigns none of those mass labels. [All receiver and control intervals]("
        + os.path.relpath(NEUTRAL_GUIDE, HERE)
        + ") · [Particle Data Group review of mixing](https://pdg.lbl.gov/2026/reviews/rpp2026-rev-neutrino-mixing.pdf)",
        "",
        "The photon and Higgs hypotheses also have count-based comparisons on their respective supplied instruments. At receiver wait four the Maxwell path-and-clock contrast is (1.839 ± 0.084) × 10⁻⁶, from two source signs with all quiet trials retained and conditioning on the source pointer. The scalar apparatus gives −0.396 + 0.299i from joint quadratures and an independently read reference. The replay also returns the coincident-time photon control and the scalar control with randomized sign. [Photon receiver counts]("
        + os.path.relpath(PHOTON, HERE)
        + ") · [Scalar counts]("
        + os.path.relpath(SCALAR, HERE)
        + ")",
        "",
        "## How to search in stages",
        "",
        "1. Record the source, conserved material inventory, transfer clock, own-reference calibration and all receiver outcomes. A signed material load does not establish a physical electric charge calibration.",
        "2. Group preparations by symmetry, charge and transport records. Keep equivalent candidates tied until one detector separates them. For a quark compare flavour-sensitive currents and colour correlations. For a neutrino the associated charged lepton defines the flavour tag.",
        "3. Use a common mass unit and count the adjustable parameters. Put the ratio or held energy beside its uncertainty and retain every candidate that was searched. A mass assembled using its experimental target belongs in the calibration column.",
        "4. Predict an unused measurement on the same preparation. Useful choices include a second momentum, conjugate response, spin rotation, polarization, a branching fraction or a neutral-current channel. Keep the conditional readout probability and the rate per original start.",
        "5. Reproduce the surviving joint predictions in independent receiver banks and against the nearest wrong species, a changed law and a source-off control. Report exclusions, surviving ties and new identifications separately.",
        "",
        "## Charged-lepton mass search",
        "",
        "On the finite 15-port guide with unit-filled reference and no extra rest offset, **every eigenvalue** of every net −1 preparation is between 16 and 462 exchange units at κ = 8. This includes every momentum band in 1,704,510 port words, together with superpositions. The largest possible heavy/light ratio is 28.875. The muon/electron ratio already exceeds 206. The exclusion uses the specified blank nearest-neighbour ring and its ordinary reference.",
        "",
        "For a port pair with unequal loads the exchange term (I−SWAP)/2 is a projection between zero and the unequal-pair projector. The diagonal part is κ times the squared difference of the two loads. Summing these two inequalities bounds the Hamiltonian above and below by diagonal measurements on load words. The exact recurrence enumerates the last port, first port and occupation counts and closes the final link around the ring. Its row multiplicities are independently verified by multinomial counts. The uniform single-vacancy winding attains the lower limit. The upper limit is an enclosure and need not be attained.",
        "",
        "Even granting the three measured negative bands an arbitrary common additive zero and positive scale, calibrating on electron and muon gives a tau mass of **209.15331 MeV/c²**. The observed mass is **1776.93 ± 0.09 MeV/c²**. Each other choice of two calibration masses also leaves a recorded third prediction. The calibration and comparison reuse known data, so this is a retrospective hold-back. [Measured masses and uncertainties](https://pdg.lbl.gov/2026/tables/rpp2026-sum-leptons.pdf)",
        "",
        "A separate control measures how many attractive-looking numerical matches can be selected from a census. Among the 452 distinct *local formation energies* there are 15,288,900 triples of different energies. Of those, 14,914 lie within 1% of the charged-lepton spacing ratio, and 93 lie inside the interval obtained by varying the three experimental masses within their quoted uncertainties. Requiring all three energies to occur in the same conserved local inventory leaves 80 and zero respectively. These are exact selection counts under the stated rules. The census makes no assumption about the probability of preparing each triple, and it measures formation energy rather than a released rest line.",
        "",
        "The absolute-energy exclusion drops a common additive offset because the native ring fixes its vacuum. The separate three-band spacing test allows that offset. A different host, charged-sector energy shift or new dynamical dressing must specify how observers measure its zero and recoil.",
        "",
        "## Can two guide bands share relativistic recoil?",
        "",
        "Release one, three or five alternating defects on the same 15-port guide. Two observers measure the resting transfer and the transfer at three shared momentum settings. For a relativistic assignment with one clock conversion and one energy offset $z$, the squared-energy increment $(E_i(k)+z)^2-(E_i(0)+z)^2$ must agree across species at each setting. The masses, clock conversion and value assigned to that momentum cancel in the pair comparison. The common offset must work at every setting.",
        "",
        "Writing $d_i=E_i(k)-E_i(0)$ and $M_i=(E_i(k)+E_i(0))/2$, a pair with unequal recoils fixes $z=-M_i+d_j(M_j-M_i)/(d_i-d_j)$. The decoder applies this identity to the joint confidence intervals from the original clock counts. It includes both quadratures, momentum and timing-filter refusals, both contrast laws, and the numerical phase allowance. The third setting uses fresh simulated counts at the first momentum beyond the two archived clock banks. Its line is also available in the finite Hamiltonian spectrum. [Finite implication](SharedRecoil.lean) · [Clock and count replay](shared_recoil.py)",
        "",
        "At the registered contrast eight, the vacancy fails to share a common offset with either composite at the first two momenta. The three- and five-defect pair passes that interval test at the first two settings. The third separates them as well. Their required offsets in exchange units are below, rounded outwards. The simultaneous coverage is at least 99% over all six sources and four modes including rest.",
        "",
        "| Shared mode on the 15-port guide | Allowed offset for three and five defects |",
        "| --- | ---: |",
    ]
    for mode, (lo, hi) in result["common_recoil_energy_zero"]["8"]["3/5"][
        "offset_by_mode"
    ].items():
        # Decimal formatting at the receipt precision preserves its outward rounding.
        lines.append(f"| {mode} | [{lo:.8f}, {hi:.8f}] |")
    lines += [
        "",
        "Every pair fails the three-momentum comparison at both contrast eight and the changed contrast four. This rules out a shared, exact relativistic dispersion on these finite modes even if each momentum can be calibrated freely. An effective long-wavelength law would need its own quantitative error bound. The three branches of the separate compiled Dirac field admit zero offset at its held axial momentum. [All pair intervals, positive control and simulated counts](shared_recoil.json)",
        "",
        "## Reproduction",
        "",
        "From the research repository root, replay all five groups, the port census, the guide coincidences, the common recoil comparison and the catalogue with",
        "",
        "```sh",
        "OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 \\",
        "  .venv/bin/python -B -m model.experiments.interval_echo_defect_catalogue.particle_search.study --groups",
        "(cd Lean && lake env lean -j1 ../model/experiments/interval_echo_defect_catalogue/particle_search/SharedRecoil.lean)",
        "(cd Lean && lake env lean -j1 ../model/experiments/interval_echo_defect_catalogue/particle_search/JointRecords.lean)",
        "```",
        "",
        "From this directory, `python3 study.py` verifies the signed field-count intervals, all 32 occupation classes, the mass envelopes, the three withheld predictions, the selection counts and this table against the stored receipts. The [shortlist](elementary_candidates.json) stores each group's test and the 17 particle hypotheses. The [search receipt](results.json) binds the inputs and group results.",
        "",
    ]
    return "\n".join(lines)


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--write", action="store_true")
    cli.add_argument(
        "--groups",
        action="store_true",
        help="also replay all group experiments and cross-group receiver comparisons",
    )
    args = cli.parse_args()
    if args.groups:
        groups = json.loads(SHORTLIST.read_bytes())["group_tests"]
        prefix = "model.experiments.interval_echo_defect_catalogue.particle_search"
        for module in [
            *(group["replay"] for group in groups.values()),
            *(t["replay"] for group in groups.values() for t in group.get("additional_tests", [])),
            "port_resolution",
            "guide_coincidences",
            "shared_recoil",
        ]:
            subprocess.run(
                [sys.executable, "-B", "-W", "error", "-m", f"{prefix}.{module}"],
                cwd=RER,
                check=True,
            )
    out = study()
    receipt = HERE / "results.json"
    if args.write:
        receipt.write_text(json.dumps(out, indent=2) + "\n")
    else:
        assert json.loads(receipt.read_text()) == out
    page = candidate_report(out)
    if args.write:
        (HERE / "README.md").write_text(page)
    else:
        assert (HERE / "README.md").read_text() == page
    print(
        json.dumps(
            {
                "spectrum": out["entire_negative_guide"]["8"],
                "tau": out["each_mass_withheld"]["tau"],
                "selection_control": out["sharp_word_selection_control"],
            },
            indent=2,
        )
    )


if __name__ == "__main__":
    main()
