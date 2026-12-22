"""Compare a native seam, the complete five-booking spectrum and a cyclic three-output reader."""

import argparse
import hashlib
import json
from itertools import combinations, permutations, product
from math import comb
from pathlib import Path

import numpy as np
from scipy.optimize import brentq
from scipy.stats import binomtest

from model.candidate_laws.mamenas_visser import candidate as mv
from model.executable_model import rotations
from .interval_spectrum import certified_span
from model.experiments.mamenas_visser.__main__ import overlap_records, rank_one
from model.experiments.mamenas_visser_family_measurements.sphere_effort.seam_spectrum import (
    coeffs,
    expected_angle,
)

HERE = Path(__file__).resolve().parent
RER = HERE.parents[4]
EXP = HERE.parents[2]
CENSUS = EXP / "mamenas_visser_family_measurements/sphere_effort/bookings.json"
GUIDE = (
    RER
    / "model/candidate_laws/interval_echo/openwave/electron_field/lepton_family/arrival_spin/recoil.json"
)
KOIDE = (
    RER
    / "evidence/custody/falsification/frozen_targets/fz10_2026-07-28/koide_balance_comparison_frozen_2026-07-28.json"
)
PDG = {
    "electron": (0.51099895069, 0.00000000016),
    "muon": (105.6583755, 0.0000023),
    "tau": (1776.93, 0.09),
}
ME, MM, MT = (v[0] for v in PDG.values())
N = 2**32
STOCK_N = 2**36
ALPHA = 0.01 / 4096
EDGE = (0, 1)
TIP = 5
SEED = 903755
HOLD = (2, 3, 5, 7, 11, 13, 17, 19, 23)
IDENTITY3 = np.eye(3)
FOURIER = np.exp(-2j * np.pi * np.outer(np.arange(3), np.arange(3)) / 3) / np.sqrt(3)
WEIGHTS = np.array([1 / np.sqrt(2), 0.5, 0.5])


def interval(h, total):
    ci = binomtest(int(h), int(total)).proportion_ci(confidence_level=1 - ALPHA)
    return np.array([ci.low, ci.high])


def triple(phi):
    return (np.sqrt(2) + 2 * np.cos(phi + 2 * np.pi * np.arange(3) / 3)) ** 2 / 12


def calibrated(values):
    ordered = np.sort(values)
    ratios = ordered / ordered[0]
    return {"ratios": ratios.tolist(), "electron_anchored_MeV": (ME * ratios).tolist()}


def cyclic_address(r):
    """Count exclusive records on independent draws with replacement from a declared sphere."""
    runs = {}
    for level in ("12", "13"):
        counts = np.array(r["levels"][level]["minority_port_histories"])[
            1, :, :, 0
        ].sum(axis=1)
        total = counts.sum()

        def xor(p, q):
            return p + q - 2 * p * q

        a, b = counts[TIP], counts[0] + counts[1]
        grid = [
            xor(counts[t[TIP]] / total, counts[[t[0], t[1]]].sum() / total)
            for t in rotations()
        ]
        angle = xor(a / total, b / total)
        # Multinomial categories can be dependent; marginal intervals and their union remain valid.
        corners = [
            xor(x, y) for x, y in product(interval(a, total), interval(b, total))
        ]
        runs[level] = {
            "singleton_counts_by_port": counts.tolist(),
            "total": int(total),
            "exact_fraction_for_archive_with_replacement": angle,
            "independent_source_fraction_interval": [min(corners), max(corners)],
            "source_fraction_implied_middle_heavy_MeV": [
                calibrated(triple(v))["electron_anchored_MeV"][1:]
                for v in (min(corners), max(corners))
            ],
            "same_address_fraction": (a + b) / total,
            "range_over_60_rotated_addresses": [min(grid), max(grid)],
            "ideal_reader_at_archive_fraction": calibrated(triple(angle)),
        }
    return runs


def spectra(census, commutator):
    ops = [mv.seam_kraus(e, np.sqrt(2.0), commutator=commutator) for e in mv.LABELLING]
    result = {}
    for fold in (False, True):
        lines = {}
        for sector, port, mask in product(range(2), range(12), range(1, 32)):
            band = slice(3 * sector, 3 * sector + 3)
            u = np.eye(3, dtype=complex)
            for j, edge in enumerate(census["incident_seam_indices"][port]):
                if mask & (1 << j):
                    u = ops[edge][sector][band, band] @ u
            # atan2 of the real orthogonal rotation stays accurate near both zero and pi.
            rotation = np.real_if_close(u)
            angle = np.arctan2(
                np.linalg.norm(rotation - rotation.T) / (2 * np.sqrt(2)),
                (np.trace(rotation) - 1) / 2,
            )
            for order in (1, 2):
                energy = order * angle
                if fold:
                    energy = min(energy, 2 * np.pi - energy)
                if energy > 1e-9:
                    key = round(float(energy), 10)
                    lines.setdefault(key, []).append([sector, port, mask, order])
        arr = np.array(sorted(lines))
        # Distinct positive lines in increasing order; at least one heavier line remains.
        low, mid = min(
            combinations(range(len(arr) - 1), 2),
            key=lambda p: abs(np.log((arr[p[1]] / arr[p[0]]) / (MM / ME))),
        )
        scale = ME / arr[low]
        # For a fixed light and heavy endpoint the Koide quotient has a unique middle minimum.
        # Thus its maximum over this finite ordered triple dictionary is at a neighboring endpoint.
        top_q, top_idx = 0.0, None
        for i, k in combinations(range(len(arr)), 2):
            if k < i + 2:
                continue
            for j in (i + 1, k - 1):
                v = arr[[i, j, k]]
                q = float(v.sum() / np.sqrt(v).sum() ** 2)
                if q > top_q:
                    top_q, top_idx = q, [i, j, k]
        # Exploratory balance-only ranking, scored separately from the muon-trained pair.
        best_balance = (1.0, None)
        for i, j in combinations(range(len(arr) - 1), 2):
            heavier = arr[j + 1 :]
            q = (arr[i] + arr[j] + heavier) / (
                np.sqrt(arr[i]) + np.sqrt(arr[j]) + np.sqrt(heavier)
            ) ** 2
            ix = int(np.argmin(abs(q - 2 / 3)))
            err = float(abs(q[ix] - 2 / 3))
            if err < best_balance[0]:
                ids = [i, j, j + 1 + ix]
                best_balance = (
                    err,
                    {
                        "indices": ids,
                        "Q": float(q[ix]),
                        "normalized_ratios": (arr[ids] / arr[i]).tolist(),
                    },
                )
        table = [
            {
                "radians_per_five_appointments": v,
                "one_word_sector_port_mask_transition": lines[v][0],
                "word_multiplicity": len(lines[v]),
            }
            for v in arr
        ]
        result["whole_cycle_principal" if fold else "tracked_double_angle"] = {
            "lines": table,
            "addressed_trials": 2 * 12 * 31 * 2,
            "distinct_lines": len(arr),
            "distinct_triples": comb(len(arr), 3),
            "all_line_span": arr[-1] / arr[0],
            "training_pair_indices": [low, mid],
            "training_mu_ratio": arr[mid] / arr[low],
            "muon_anchored_to_electron_MeV": arr[mid] * scale,
            "held_tau_allowed_MeV": [arr[mid + 1] * scale, arr[-1] * scale],
            "closest_to_Koide_after_scanning": best_balance[1],
            "largest_Koide_quotient": top_q,
            "largest_Koide_indices": top_idx,
            "one_percent_two_ratio_matches": sum(
                1
                for i, j in combinations(range(len(arr) - 1), 2)
                if abs(arr[j] / arr[i] / (MM / ME) - 1) <= 0.01
                for k in range(j + 1, len(arr))
                if abs(arr[k] / arr[i] / (MT / ME) - 1) <= 0.01
            ),
        }
    return result


def axes(edge, contrast):
    op = mv.seam_kraus(edge, contrast)[0][:3, :3].real
    axis = np.array([op[2, 1] - op[1, 2], op[0, 2] - op[2, 0], op[1, 0] - op[0, 1]])
    axis /= np.linalg.norm(axis)
    v, w = mv.port_vectors()[0][list(edge)]
    x = (w - v) / np.linalg.norm(w - v)
    y = np.cross(axis, x)
    plus = (x - 1j * y) / np.sqrt(2)
    frame = np.column_stack((axis, plus, plus.conj()))
    if np.linalg.norm(frame.conj().T @ frame - IDENTITY3) > 1e-12:
        raise ArithmeticError("local circular phase convention failed")
    return frame


def read(psi, analyzers):
    return abs(analyzers.conj().T @ psi) ** 2


def draws(rng, p):
    p = np.maximum(np.array(p), 0.0)
    if abs(p.sum() - 1) > 1e-10:
        raise ArithmeticError("undeclared probability loss")
    return rng.multinomial(N, p / p.sum()).tolist()


def counts_to_masses(counts, light, middle, heavy):
    # Character ordering was fixed from the common phase branch, outside the sampling.
    idx = [light, middle, heavy]
    if not counts[light] or sorted(idx, key=lambda k: counts[k]) != idx:
        raise ArithmeticError("unresolved order")
    ci = [interval(h, N) for h in counts]
    points = [ME * counts[i] / counts[light] for i in idx]
    return {
        "electron_anchored_MeV": points,
        "middle_heavy_count_intervals_MeV": [
            [
                (ME - PDG["electron"][1]) * ci[i][0] / ci[light][1],
                (ME + PDG["electron"][1]) * ci[i][1] / ci[light][0],
            ]
            for i in (middle, heavy)
        ],
    }


def pulse_readout(name, target, rng):
    nominal_phi = brentq(
        lambda phi: expected_angle(phi, coeffs(0), True) - target, 0.0, 2.0
    )
    x, y, _ = IDENTITY3
    ref = np.sqrt(1 - nominal_phi / 2) * x + np.sqrt(nominal_phi / 2) * y
    stock = overlap_records(rank_one(x), rank_one(ref), rng, STOCK_N, alpha=ALPHA)
    phi = stock["phi_estimate"]
    s = np.sqrt(phi)
    frame = axes(EDGE, s)
    analyzers = frame @ FOURIER
    launch = frame @ WEIGHTS
    u = mv.seam_kraus(EDGE, s)[0][:3, :3]
    blocked = mv.seam_kraus(EDGE, s, commutator=False)[0][:3, :3]
    effective = expected_angle(phi, coeffs(0), True)
    if max(abs(read(u @ launch, analyzers) - triple(effective))) > 1e-12:
        raise ArithmeticError(
            "native gate and cyclic reader disagree with their instrument equation"
        )
    # The positive and axial modes also support a separate time reference.
    ref_source = (frame[:, 0] + frame[:, 1]) / np.sqrt(2)
    t_meter = 8
    after = np.linalg.matrix_power(u, t_meter) @ ref_source
    labs = []
    for lab in range(2):
        # Signed quadratures are resolved by two binary complementary projectors in their plane.
        plus = [(frame[:, 0] + phase * frame[:, 1]) / np.sqrt(2) for phase in (1, 1j)]
        quadratures = [int(rng.binomial(N, abs(np.vdot(a, after)) ** 2)) for a in plus]
        z = 2 * np.array(quadratures) / N - 1
        reference_angle = np.arctan2(z[1], z[0]) / t_meter
        radius = (
            np.arcsin(
                np.sqrt(2) * np.sqrt(2 * np.log(2 / ALPHA) / N) / np.linalg.norm(z)
            )
            / t_meter
        )
        counts = draws(rng, read(u @ launch, analyzers))
        # The historical phase branch fixes the light/middle/heavy labels before these counts.
        order = np.argsort(triple(target)).tolist()
        fit = counts_to_masses(counts, *order)
        held = []
        for t in HOLD:
            actual = draws(rng, read(np.linalg.matrix_power(u, t) @ launch, analyzers))
            predicted = triple(t * reference_angle)
            d = t * radius * (np.sqrt(2) + 2) / 3
            measured = np.array([interval(h, N) for h in actual])
            agrees = np.all(
                (predicted + d >= measured[:, 0]) & (predicted - d <= measured[:, 1])
            )
            held.append(
                {
                    "accepted_ticks": t,
                    "counts": actual,
                    "forecast": predicted.tolist(),
                    "max_absolute_residual": max(abs(np.array(actual) / N - predicted)),
                    "all_count_bands_compatible": bool(agrees),
                }
            )
        labs.append(
            {
                "reader": lab + 1,
                "counts": counts,
                "readout": fit,
                "eight_tick_xy_plus": quadratures,
                "adjacent_frequency_per_tick": reference_angle,
                "frequency_interval": [
                    reference_angle - radius,
                    reference_angle + radius,
                ],
                "verified_shared_two_harmonics": all(
                    row["all_count_bands_compatible"] for row in held
                ),
                "held_counts": held,
                "same_source_reader_changed_gate_counts": draws(
                    rng, read(blocked @ launch, analyzers)
                ),
                "same_bookings_dephased_counts": draws(
                    rng, abs(FOURIER.T) ** 2 @ (WEIGHTS**2)
                ),
            }
        )
    return {
        "name": name,
        "angle_requested": target,
        "nominal_squared_stock": nominal_phi,
        "booked_squared_stock": phi,
        "stock": stock,
        "implemented_angle": effective,
        "ideal_at_requested_phase": calibrated(triple(target)),
        "ideal_at_booked_phase": calibrated(triple(effective)),
        "readers": labs,
    }


def geometry_test(pulse, rng):
    vertices = mv.port_vectors()[0]
    face = [0, 1, 5]
    source = vertices[face].T
    s = np.sqrt(pulse["booked_squared_stock"])
    base = axes(EDGE, s) @ FOURIER
    covariance_error = 0
    for turn in rotations():
        rotated_face = [turn[p] for p in face]
        spatial_rotation = vertices[rotated_face].T @ np.linalg.inv(source)
        target = axes((turn[0], turn[1]), s) @ FOURIER
        covariance_error = max(
            covariance_error, np.linalg.norm(target - spatial_rotation @ base)
        )
        if rotated_face == [1, 5, 0]:
            chance = abs(base.conj().T @ spatial_rotation @ base) ** 2
    if covariance_error > 1e-11 or not np.allclose(chance.sum(axis=0), 1):
        raise ArithmeticError(
            "transport of the marked apparatus does not respect the cell action"
        )
    # Columns are the enrolled k. Compare the physical face turn to both cyclic label permutations.
    seq = range(3)
    best = max(
        (float(np.mean([chance[perm[k], k] for k in seq])), list(perm))
        for perm in permutations(seq)
    )
    return {
        "addressed_face": face,
        "proper_rotations": len(rotations()),
        "covariance_error": covariance_error,
        "fixed_analyzer_physical_face_turn_probabilities": chance.tolist(),
        "fixed_analyzer_best_permutation_mean": best,
        "physical_face_turn_means_for_cyclic_shifts": [
            float(np.mean([chance[(k + d) % 3, k] for k in seq])) for d in (1, 2)
        ],
        "two_readers_counts_by_launch": [
            [draws(rng, chance[:, k]) for k in seq] for _ in range(2)
        ],
    }


def moving_masses():
    receipt = json.loads((HERE.parent / "results.json").read_bytes())
    readers = []
    for lab in receipt["labs"]:
        rows = [
            lab["meshes"]["128"][s]["appointments"][-1]["moving_fit"]
            for s in ("routed_second", "routed_first")
        ]
        lo, hi = [r["inertial_mass_interval"] for r in rows]
        readers.append(
            {
                "sector_one_then_zero_chart_masses": [
                    r["inertial_mass_hbar_one"] for r in rows
                ],
                "if_light_is_electron_other_MeV": ME
                * rows[1]["inertial_mass_hbar_one"]
                / rows[0]["inertial_mass_hbar_one"],
                "ratio_interval": [hi[0] / lo[1], hi[1] / lo[0]],
                "other_mass_interval_MeV": [
                    (ME - PDG["electron"][1]) * hi[0] / lo[1],
                    (ME + PDG["electron"][1]) * hi[1] / lo[0],
                ],
            }
        )
    return readers


def postselection_cost(pulse, rng):
    """Measure the three Lüders-selected output tags against their host and their own earlier stock."""
    phi = pulse["booked_squared_stock"]
    u = mv.seam_kraus(EDGE, np.sqrt(phi))[0][:3, :3]
    frame = axes(EDGE, np.sqrt(phi))
    projectors = frame @ FOURIER
    incident = u @ frame @ WEIGHTS
    host = rank_one(frame[:, 0])
    rows = []
    for k in range(3):
        effect = rank_one(projectors[:, k])
        weight, selected = mv.lueders(rank_one(incident), effect)
        selected_after = mv.channel(mv.seam_kraus(EDGE, np.sqrt(phi)), selected)
        angle = pulse["implemented_angle"]
        saved = ((1 + 2 * np.cos(angle)) / 3) ** 2
        if not np.allclose(selected, effect) or not np.isclose(
            mv.probability(selected_after, effect), saved
        ):
            raise ArithmeticError(
                "outcome preparation or equal-return implication failed"
            )
        readers = []
        for _ in range(2):
            before = overlap_records(host, selected, rng, N, alpha=ALPHA)
            after = overlap_records(host, selected_after, rng, N, alpha=ALPHA)
            change = overlap_records(selected, selected_after, rng, N, alpha=ALPHA)
            readers.append(
                {
                    "squared_mismatch_to_host_before": before,
                    "squared_mismatch_to_host_after": after,
                    "squared_one_service_change": change,
                    "host_mismatch_reduction_interval": [
                        before["phi_interval"][0] - after["phi_interval"][1],
                        before["phi_interval"][1] - after["phi_interval"][0],
                    ],
                }
            )
        rows.append(
            {"character": k, "admission_probability": weight, "readers": readers}
        )
    return {
        "occupied_host_and_held_signal_sharply_in_sector": 0,
        "equal_computed_host_mismatch": 4 / 3,
        "common_booked_effort_per_tick": phi,
        "equal_computed_one_service_change": 2 * (1 - saved),
        "rows": rows,
    }


def experiment():
    from model.candidate_laws.interval_echo.clock import material_replay
    from model.executable_model import federation
    from model.experiments.interval_echo_clock.publication import SCHEDULE
    from model.experiments.mamenas_visser.clock_bridge import SEEDS

    clocks = []
    for seed in SEEDS:
        clock = material_replay(federation(0), 4 * SCHEDULE, seed=seed)
        events = [i for i, e in enumerate(clock["local_events"], 1) if e["tick"]]
        if len(events) != clock["reunion"]["traveller"] or len(events) < max(HOLD):
            raise ArithmeticError(
                "receivers did not witness the declared clock appointments"
            )
        clocks.append(
            {
                "seed": seed,
                "opportunities_at_appointments": events[: max(HOLD)],
                "reunion_ticks": len(events),
            }
        )
    rng = np.random.default_rng(SEED)
    census = json.loads(CENSUS.read_bytes())
    addresses = cyclic_address(census)
    target = MM / ME
    # Positive roots have a fixed ascending order on this branch between the equal-arm and dark-port limits.
    fit = brentq(
        lambda angle: calibrated(triple(angle))["ratios"][1] - target,
        0.0,
        np.pi / 12 - 1e-8,
        xtol=1e-15,
    )
    phases = {
        "uniform_geometry": 2 / 9,
        "level_12": addresses["12"]["exact_fraction_for_archive_with_replacement"],
        "level_13": addresses["13"]["exact_fraction_for_archive_with_replacement"],
        "same_address_control": 1 / 4,
        "one_muon_ratio_calibration": fit,
    }
    pulse = {k: pulse_readout(k, v, rng) for k, v in phases.items()}
    guide = json.loads(GUIDE.read_bytes())["family"]
    gd = calibrated(guide["masses_from_positive_gaps"])
    gd["residual_MeV"] = (np.array(gd["electron_anchored_MeV"]) - [ME, MM, MT]).tolist()
    gd["A_from_moving_gaps"] = guide["stiffness_from_positive_gaps"]
    gd["largest_third_mode_residual"] = max(
        abs(
            np.array(guide["predicted_third_positive_recoil"])
            - guide["measured_third_positive_recoil"]
        )
    )
    golden = (3 + np.sqrt(5)) / 2
    exact = np.array([1.0, 2.0, golden, 2 * golden])

    def sha(p):
        return hashlib.sha256(p.read_bytes()).hexdigest()

    cost = postselection_cost(pulse["uniform_geometry"], rng)
    return {
        "schema": "oph.mv.charged.lepton_calibration.v1",
        "PDG_2026_table": "https://pdg.lbl.gov/2026/tables/rpp2026-sum-leptons.pdf",
        "PDG_mass_MeV_and_standard_uncertainty": PDG,
        "physical_mass_ratios": [1.0, target, MT / ME],
        "method_sha256": sha(HERE / "PROTOCOL.md"),
        "archive_census_sha256": sha(CENSUS),
        "seed": SEED,
        "clock_appointments": clocks,
        "shots_per_terminal_bank": N,
        "shots_per_stock_bank": STOCK_N,
        "elementary_99pct_bound_budget": 4096,
        "one_seam_positive_lines_at_one_booking_normalized": exact.tolist(),
        "one_seam_complete_triples": [
            calibrated(exact[list(kk)]) for kk in combinations(range(4), 3)
        ],
        "outward_all_word_bounds": {
            "registered": certified_span(census["incident_seam_indices"]),
            "commutator_off": certified_span(census["incident_seam_indices"], False),
        },
        "routed_inertial_mass_reanalysis": moving_masses(),
        "five_appointment_words": {
            "registered": spectra(census, True),
            "commutator_off": spectra(census, False),
        },
        "conditional_three_tag_maintenance": cost,
        "singleton_geometric_read": addresses,
        "qutrit_pulse": pulse,
        "proper_rotations_and_face": geometry_test(pulse["uniform_geometry"], rng),
        "supplied_incidence_grade_dispersion": gd,
        "frozen_conditional_Koide_tau": json.loads(KOIDE.read_bytes())[
            "conditional_tau"
        ],
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    out = json.dumps(experiment(), indent=2, allow_nan=False) + "\n"
    path = HERE / "results.json"
    if args.check:
        if out != path.read_text():
            raise SystemExit("Charged mass calibration did not reproduce")
        print(
            "Reproduced the charged-lepton calibration, native spectrum, two-reader counts and held comparisons."
        )
    else:
        path.write_text(out)
