"""Audit delay and work in a literal retained marked boundary comparison."""

import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
import sympy as sp

from ...observer_atlas.smart_batch.records import counts, digest, radius
from ..delayed_field_apertures import __main__ as delayed
from ..formed_source_work import __main__ as formed
from ..ordinary_loop_pickup import __main__ as ordinary
from ..phase_even_work_pickup import __main__ as heat
from ..source_removed_field import __main__ as field

HERE = Path(__file__).parent
OUT = HERE / "records.json"
STATIONS = (275127, 275131)
SHOTS = 2**21
R = np.arange(3)
STOPS = (1, 3, 4, 7, 10)
PAUSES = (0, 3)
TOL = 3e-12


def record(p):
    return np.round(p, 12).tolist()


def marked_catalogue(topology, ring):
    by_row = {o["row"]: o["sector_word"] for o in topology["enrolled_owners"]}
    ports = ordinary.law.port_vectors()[1]
    phi = (1 + sp.sqrt(5)) / 2
    coefficients = (0, 1, -1, phi, -phi, 1 - phi, phi - 1)
    frame = [
        sp.Matrix([min(coefficients, key=lambda a: abs(float(a) - c)) for c in port])
        for port in ports
    ]
    np.testing.assert_allclose(
        [list(map(float, p)) for p in frame], ports, atol=TOL, rtol=0
    )
    axes = {
        e: tuple(
            sp.expand(x)
            for x in frame[e[0]]
            + frame[e[1]]
            + sp.sqrt(6) / 4 * frame[e[0]].cross(frame[e[1]])
        )
        for e in ordinary.law.LABELLING
    }
    squared_norm = {
        sp.expand(sp.Matrix(axis).dot(sp.Matrix(axis))) for axis in axes.values()
    }
    (normalization,) = squared_norm
    sites = {r["owner"] for r in ring}
    permitted = {
        row: {e for e in axes if all(by_row[row] >> p & 1 for p in e)} for row in sites
    }
    return axes, permitted, normalization


def clock_cuts(topology, ring, path):
    axes, permitted, norm_sq = marked_catalogue(topology, ring)
    graph = ordinary.survey.graph(
        [r["owner"] for r in ring], [tuple(map(tuple, r["gateway"])) for r in ring]
    )
    far = path[-1]
    lower, higher = (r[0] for r in path[-2:])
    assert far[0] == higher
    for a in permitted[lower]:
        for b in permitted[higher]:
            assert axes[a] != axes[b]
    tested_paths = []
    for axis in sorted(set(axes.values()), key=str):
        owners = {
            row
            for row, edges in permitted.items()
            if any(axes[e] == axis for e in edges)
        }
        if {ordinary.SOURCE[0], far[0]} <= owners:
            allowed = {
                a: [b for b in neighbors if b[0] in owners]
                for a, neighbors in graph.items()
                if a[0] in owners
            }
            parents = ordinary.survey.shortest_routes(allowed, ordinary.SOURCE)
            tested_paths.append(
                {
                    "admitted_owners": sorted(owners),
                    "source_and_opposite_axis": list(map(str, axis)),
                    "opposite_reachable": far in parents,
                }
            )
    assert tested_paths and not any(hit["opposite_reachable"] for hit in tested_paths)
    native_best = min(
        (
            float(
                sp.sqrt(
                    sp.expand(
                        (sp.Matrix(axes[a]) - sp.Matrix(axes[b])).norm() ** 2 / norm_sq
                    )
                )
            ),
            a,
            b,
        )
        for a in sorted(permitted[lower])
        for b in sorted(permitted[higher])
    )
    return (
        permitted,
        native_best,
        {
            "catalogue": {str(r): sorted(e) for r, e in sorted(permitted.items())},
            "opposite_contact_owner_rows": [lower, higher],
            "best_opposite_pair": [native_best[1], native_best[2]],
            "best_opposite_rung_operator_mismatch": round(native_best[0], 12),
            "common_axis_routes_including_alternate_side": tested_paths,
        },
    )


def local_clock(row, edge, seed):
    angle = np.sqrt(ordinary.CAL_COUNT / 2)
    gamma, delta = ordinary.law.cell_seam_terms(edge)
    generator = (-ordinary.law.THETA * (1j * angle * gamma + angle**2 * delta))[3:, 3:]
    energy, basis = np.linalg.eigh(generator)
    exact_gap = energy[1] - energy[0]
    np.testing.assert_allclose(np.diff(energy), exact_gap, atol=TOL, rtol=0)
    turn = formed.rotation(edge, ordinary.CAL_COUNT, 1)
    np.testing.assert_allclose(
        turn @ basis, basis * np.exp(-1j * energy), atol=TOL, rtol=0
    )
    state = (basis[:, 0] + basis[:, 1]) / np.sqrt(2)
    reference = [(basis[:, 0] + p * basis[:, 1]) / np.sqrt(2) for p in (1, -1j)]
    p = [abs(np.vdot(r, turn @ state)) ** 2 for r in reference]
    banks = {}
    for station in STATIONS:
        b = np.random.default_rng([station, seed, row, *edge]).binomial(SHOTS, p)
        measured = np.arctan2(*(2 * b / SHOTS - 1)[::-1])
        error = np.arcsin(2 * np.sqrt(2) * radius(SHOTS))
        assert abs(measured - exact_gap) < error
        banks[str(station)] = {
            "X_Y_plus_counts": b.tolist(),
            "gap_radians": round(float(measured), 12),
        }
    return basis, {
        "row": row,
        "edge": edge,
        "reference_count": ordinary.CAL_COUNT,
        "ramsey_banks": banks,
        "gap_radians": round(float(exact_gap), 12),
        "simultaneous_99pct_halfwidth": round(float(error), 12),
    }


def raw_comparison(donor, pickup, rung):
    product = np.outer(donor[:, rung], pickup[:, 0])
    readings = []
    for sign in (1, -1):
        native = (product + sign * product.T) / 2
        readings.append(abs(donor.conj().T @ native @ pickup.conj()) ** 2)
    probability = np.array(readings)
    np.testing.assert_allclose(probability.sum(), 1, rtol=0, atol=TOL)
    return probability


def comparator_audit(bases, turns, seed):
    left, right = bases
    h = np.diag(R)
    gap = np.linalg.norm(left @ h @ left.conj().T - right @ h @ right.conj().T, 2)
    outgoing = {}
    meters = field.turn_meters(bases, turns)
    for r in R:
        actual = raw_comparison(left, right, r)
        delta = R[:, None] + R - r
        work = float(np.sum(actual * delta))
        by_count = {}
        for n in range(9):
            station_counts = {}
            for station in STATIONS:
                rng = np.random.default_rng([station, seed, int(r), n])
                booked = counts(rng, actual, SHOTS)
                pointers = np.zeros((2, 3, ordinary.LEVELS), dtype=np.int64)
                for signed, a, b in np.argwhere(booked):
                    for side, end in enumerate((a, b)):
                        raw = counts(
                            rng, meters[n][side][end], int(booked[signed, a, b])
                        )
                        corrected = heat.corrected_histogram(raw, ordinary.COLD_STORE)
                        assert corrected[end] == booked[signed, a, b]
                        pointers[side] += raw.sum(axis=0)
                station_counts[str(station)] = {
                    "compared_sign_donor_pickup_rung": booked.tolist(),
                    "local_final_material_and_reserve": pointers.tolist(),
                }
            by_count[str(n)] = station_counts
        outgoing[str(r)] = {
            "actual_sign_and_energy_distribution": record(actual),
            "mean_comparison_work_rungs": round(work, 12),
            "positive_pickup_raw_probability": round(float(actual[:, :, 1:].sum()), 12),
            "two_local_meters_every_count": by_count,
        }
    return {
        "spectral_axis_operator_mismatch_rungs": round(float(gap), 12),
        "incoming_source_rungs": outgoing,
    }


def phase_control(wave, basis, turn, sign):
    # Keep the two actual excited-rung populations and impose their two
    # opposite local phase readings. No comparison sign feeds the receiver.
    coeff = basis.conj().T @ wave
    excitation = abs(coeff[1:])
    admission = float(excitation @ excitation)
    prepared = basis @ np.r_[0, excitation[0], sign * 1j * excitation[1]]
    pair = np.outer(prepared, basis[:, 0])
    ground = turn @ basis[:, 0]
    ground_projector = np.outer(ground, ground.conj())
    positive_projector = np.eye(3) - ground_projector
    p = 0
    for comparison in (1, -1):
        native = (pair + comparison * pair.T) / 2
        after = turn @ native @ turn.T
        # The receiver's local positive-band herald already implies a cold
        # donor. The donor ground line factors out without a passed report.
        picked = after @ positive_projector.T
        np.testing.assert_allclose(ground_projector @ picked, picked, rtol=0, atol=TOL)
        pickup = turn.conj().T @ (picked.T @ ground.conj())
        arrival = basis.conj().T @ pickup
        np.testing.assert_allclose(abs(arrival[1:]), excitation / 2, rtol=0, atol=TOL)
        p += abs(np.vdot([1, 1j], arrival[1:])) ** 2 / 2
    assert 0 <= p <= admission / 2 + TOL
    return [float(p), float(admission / 2 - p), 1 - admission / 2]


def schedule_reads(population, hops, turn_meters, word, date, seed, side):
    outcomes = {}
    for wait in PAUSES:
        outcomes[str(wait)] = {}
        for t in STOPS:
            contacts = min(hops, max(0, t - wait))
            probability = 2 ** (-hops) if contacts == hops else 0
            emitted = 0.5 if contacts else 0
            ordinary_count = word[t - 1].bit_count()
            banks = {}
            for source_on in (False, True):
                for station in STATIONS:
                    rng = np.random.default_rng(
                        [station, date, seed, side, wait, t, int(source_on)]
                    )
                    start = counts(rng, population if source_on else [1, 0, 0], SHOTS)
                    counts_joint = np.zeros((3, 3, 3), dtype=np.int64)
                    pointers = np.zeros((2, 3, ordinary.LEVELS), dtype=np.int64)
                    for rung, total in enumerate(start):
                        if rung:
                            c = rng.multinomial(
                                int(total),
                                [1 - emitted, probability, emitted - probability],
                            )
                        else:
                            c = [total, 0, 0]
                        for n, (loss, gain, residue) in zip(
                            c,
                            ((0, 0, 0), (rung, rung, 0), (rung, 0, rung)),
                            strict=True,
                        ):
                            if not n:
                                continue
                            received = []
                            for end, raw_rung in enumerate((rung - loss, gain)):
                                draw = counts(
                                    rng,
                                    turn_meters[ordinary_count][end][raw_rung],
                                    int(n),
                                )
                                corrected = heat.corrected_histogram(
                                    draw, ordinary.COLD_STORE
                                )
                                assert corrected[raw_rung] == n
                                received.append(int(np.flatnonzero(corrected)[0]))
                                pointers[end] += draw.sum(axis=0)
                            assert rung - received[0] == received[1] + residue
                            counts_joint[rung - received[0], received[1], residue] += n
                    key = (
                        ("source_kept" if source_on else "source_removed")
                        + "/"
                        + str(station)
                    )
                    banks[key] = {
                        "corrected_loss_gain_residue": counts_joint.tolist(),
                        "local_turn_material_and_reserves": pointers.tolist(),
                        "matched_positive": int(
                            counts_joint[1, 1, 0] + counts_joint[2, 2, 0]
                        ),
                    }
                    if not source_on or not probability:
                        assert banks[key]["matched_positive"] == 0
            outcomes[str(wait)][str(t)] = {
                "ordinary_count": ordinary_count,
                "retained_contacts": contacts,
                "banks": banks,
                "exact_arrival_probability_given_positive_source": probability,
            }
    return outcomes


def fresh_ranges(graph, endpoints):
    tree = ordinary.survey.shortest_routes(graph, ordinary.SOURCE)
    result = {}
    for label, endpoint in endpoints.items():
        path = ordinary.survey.path_to(ordinary.SOURCE, endpoint, tree)
        result[label] = [
            {
                "key": ordinary.relay.echo(
                    route, np.random.default_rng([275121, endpoint[0], i])
                ),
                "marker": ordinary.relay.marker(
                    route, np.random.default_rng([275123, endpoint[0], i])
                ),
            }
            for i, route in enumerate((path, path[::-1]))
        ]
    return result


def acquire():
    t, archive, indices, orientations, _, _ = ordinary.closed.enroll()
    _, _, _, _, geometry = ordinary.circuit_carrier(t, indices, orientations)
    ring = geometry["cycle"]
    far = ordinary.range_protocol.opposite_pickup(ring)
    graph = ordinary.survey.graph(
        [r["owner"] for r in ring], [tuple(map(tuple, r["gateway"])) for r in ring]
    )
    path = ordinary.survey.path_to(
        ordinary.SOURCE, far, ordinary.survey.shortest_routes(graph, ordinary.SOURCE)
    )
    assert len(path) == 8
    survey = fresh_ranges(graph, {"near": ordinary.PICKUP, "far": far})
    catalogue, best, cuts = clock_cuts(t, ring, path)
    by_row = {o["row"]: i for i, o in enumerate(t["enrolled_owners"])}
    source_row, source_port = ordinary.SOURCE
    near_row, near_port = ordinary.PICKUP
    common = min(catalogue[source_row])
    assert common in catalogue[near_row]
    source, source_clock = local_clock(source_row, common, 275137)
    near, near_clock = local_clock(near_row, common, 275141)
    unaligned, unaligned_clock = local_clock(near_row, min(catalogue[near_row]), 275143)
    far_left, far_left_clock = local_clock(path[-2][0], best[1], 275147)
    far_right, far_right_clock = local_clock(far[0], best[2], 275149)
    np.testing.assert_array_equal(source, near)
    assert (
        len(
            {
                r["gap_radians"]
                for r in (
                    source_clock,
                    near_clock,
                    unaligned_clock,
                    far_left_clock,
                    far_right_clock,
                )
            }
        )
        == 1
    )
    ports, _ = heat.contact(t, by_row, ordinary.SOURCE, ordinary.PICKUP)
    native = [formed.rotation(ports, n, 1) for n in range(9)]
    near_meter = field.turn_meters([source, near], native)
    # The held far native product gateway is passive. The reference chart
    # alignment itself is a separate supplied control at this address.
    far_identity = field.turn_meters([source], [np.eye(3)])[0][0]
    far_meter = [[row[0], far_identity] for row in near_meter]
    literal_audits = {
        "near_original": comparator_audit([source, unaligned], native, 275151),
        "near_common_native_reference": comparator_audit(
            [source, near], native, 275153
        ),
        "opposite_best_native_reference_pair": comparator_audit(
            [far_left, far_right], [np.eye(3)] * 9, 275155
        ),
    }
    assert (
        literal_audits["near_common_native_reference"][
            "spectral_axis_operator_mismatch_rungs"
        ]
        == 0
    )
    for rung in (1, 2):
        np.testing.assert_allclose(
            raw_comparison(source, near, rung)[:, 0, rung],
            [0.25, 0.25],
            rtol=0,
            atol=TOL,
        )
    history = json.loads(delayed.OUT.read_text())
    held = {d["date"]: d["books"] for d in history["held_dates"]}
    data = []

    def booking(**entry):
        if entry["lag"]:
            return
        date = entry["start"]
        stock = ordinary.get_stock(t, entry, by_row[source_row], source_port, 1)
        population = abs(source.conj().T @ stock) ** 2
        row = {}
        for seed, saved in held[date].items():
            word = saved["complete_gateway_word"]
            assert len(word) == 64
            ordinary_banks = [
                bank
                for pickup in saved["joined_source_loss_pickup_residue"][
                    "ordinary_material"
                ].values()
                for stop in pickup.values()
                for bank in stop.values()
            ]
            for bank in ordinary_banks:
                assert (
                    bank["signed_corrected_loss_gain_residue"][0][0][0]
                    == history["work_bank_size"]
                )
            phase = {}
            for sign in (-1, 1):
                law = phase_control(stock, source, native[word[0].bit_count()], sign)
                phase[str(sign)] = {
                    "phase_plus_minus_and_refusal": record(law),
                    "banks": {
                        str(b): counts(
                            np.random.default_rng(
                                [b, date, int(seed), sign + 1, 275161]
                            ),
                            law,
                            SHOTS,
                        ).tolist()
                        for b in STATIONS
                    },
                }
            row[seed] = {
                "complete_word": word,
                "same_word_native_live_and_source_removed_read_sha256": sha256(
                    json.dumps(
                        saved["native_live_and_source_removed_terminal_words"],
                        separators=(",", ":"),
                    ).encode()
                ).hexdigest(),
                "ordinary_delivery_control": {
                    "held_apertures": history["held_apertures"],
                    "unchanged_loss_gain_residue_starts": len(ordinary_banks)
                    * history["work_bank_size"],
                },
                "near_retained_phase": phase,
                "near_matched_native_reference": schedule_reads(
                    population, 1, near_meter, word, date, int(seed), 0
                ),
                "far_supplied_chart_alignment": schedule_reads(
                    population, 7, far_meter, word, date, int(seed), 1
                ),
            }
        data.append(
            {"date": date, "formed_source_rung_law": record(population), "books": row}
        )

    replay = ordinary.routes.run(
        tuple(n - 1 for n in sorted(held)),
        topology=t,
        source=archive,
        record_booking=booking,
    )
    return {
        "design_sha256": digest(HERE / "DESIGN.md"),
        "long_native_fields_sha256": digest(delayed.OUT),
        "archive_comparison_and_terminal_bits": [
            replay["original_distinct_comparison_bits_checked"],
            replay["original_terminal_bits_checked"],
        ],
        "timing_controls": {
            name: {
                s: f["first_nonzero_incident_midpoint"]
                for s, f in arm["pickups"].items()
            }
            for name, arm in history["field_replay"].items()
        },
        "ranges": survey,
        "catalogue_audit": cuts,
        "reference_banks": [
            source_clock,
            near_clock,
            unaligned_clock,
            far_left_clock,
            far_right_clock,
        ],
        "literal_comparator_work": literal_audits,
        "shots_per_bank": SHOTS,
        "held_dates": data,
    }


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--write", action="store_true")
    data = json.dumps(acquire(), separators=(",", ":"), allow_nan=False) + "\n"
    if p.parse_args().write:
        OUT.write_text(data)
    elif OUT.read_text() != data:
        raise SystemExit("The retained boundary timing receipt differs from replay")
    print("Verified retained boundary delays and native clock compatibility audit")
