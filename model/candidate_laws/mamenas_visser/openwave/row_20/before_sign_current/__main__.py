"""Test which pre-commit pointer records can carry signed boundary work."""

import argparse
import json
from pathlib import Path

import numpy as np

from ...observer_atlas.smart_batch.records import counts, digest, radius
from ..delayed_field_apertures import __main__ as delayed
from ..formed_source_work import __main__ as formed
from ..joint_current_aperture import __main__ as joint
from ..ordinary_loop_pickup import __main__ as ordinary
from ..phase_even_work_pickup import __main__ as heat
from ..retained_boundary_delay import __main__ as retained

HERE = Path(__file__).parent
OUT = HERE / "records.json"
STATIONS = (295141, 295147)
SHOTS = 2**18
STOPS = (1, 3, 4, 7)
WAITS = (0, 3)
TOL = 3e-12
SIGNS = (-1, 1)
P = tuple((joint.IDENTITY + sign * joint.SWAP) / 2 for sign in SIGNS)
INTENSITY = 3 / 5


def tidy(a):
    return np.round(a, 12).tolist()


def phase_dilation(wave, phase):
    return np.stack((P[0] @ wave, phase * (P[1] @ wave)), axis=1)


def pointer_weights(sign, axis):
    # Exact square-root decomposition at strength 3/5.
    return np.sqrt(0.45) * joint.IDENTITY + sign * np.sqrt(0.05) * axis


def openings(emitter):
    wave = np.eye(2)[:, emitter]
    pure = np.outer(wave, wave)
    axis_x = joint.SWAP
    # Ancilla order is minus then plus. The sign of current is fixed by
    # the right-side occupation convention in the existing aperture.
    axis_y = joint.CURRENT
    result = {}
    ordinary_book = np.zeros((3, 3, 2, 2), dtype=complex)
    ordinary_book[0, 0] = pure
    result["ordinary"] = ordinary_book
    v = phase_dilation(wave, 1)
    traced = np.zeros_like(ordinary_book)
    traced[0, 0] = v @ v.conj().T
    result["erased_pointer"] = traced
    sharp = np.zeros_like(ordinary_book)
    for i, projector in enumerate(P, 1):
        sharp[0, i] = projector @ pure @ projector
    result["sharp_commit"] = sharp
    for name, axis, relative_phase, endpoint in (
        ("partial_x", axis_x, 1, "uncut"),
        ("partial_y", axis_y, 1, "uncut"),
        ("partial_reversed_y", -axis_y, 1, "uncut"),
        ("partial_y_rephased", axis_y, 1j, "uncut"),
        ("partial_x_rephased", axis_x, 1j, "uncut"),
        ("partial_y_then_fresh_commit", axis_y, 1, "fresh"),
        ("partial_y_then_old_sign", axis_y, 1, "old"),
    ):
        changed = phase_dilation(wave, relative_phase)
        matrix = np.zeros_like(ordinary_book)
        for i, sign in enumerate(SIGNS, 1):
            branch = changed @ pointer_weights(sign, axis).T
            density = branch @ branch.conj().T
            if endpoint == "fresh":
                for j, projector in enumerate(P, 1):
                    matrix[i, j] = projector @ density @ projector
            elif endpoint == "old":
                for j, output in enumerate(branch.T, 1):
                    matrix[i, j] = np.outer(output, output.conj())
            else:
                matrix[i, 0] = density
        result[name] = matrix
    for polarity, name in ((1, "coherent_positive"), (-1, "coherent_negative")):
        u = (joint.IDENTITY + 1j * polarity * joint.SWAP) / np.sqrt(2)
        alternative = np.zeros_like(ordinary_book)
        alternative[0, 0] = u @ pure @ u.conj().T
        result[name] = alternative
    return result


def observer_law(aperture, embedding):
    law = np.zeros((3, 3, 2, 2, 2))
    for label in np.ndindex(aperture.shape[:2]):
        physical = embedding @ aperture[label] @ embedding.conj().T
        read = embedding.conj().T @ physical @ embedding
        law[label] = joint.instrument(read)
    np.testing.assert_allclose(law.sum(), 1, atol=TOL, rtol=0)
    return law


def summaries(law, emitter):
    averaged = joint.values(law.sum(axis=(0, 1)))
    by_pointer = []
    for value in law:
        weight = value.sum()
        by_pointer.append(
            [
                round(float(weight), 12),
                tidy(joint.values(value.sum(axis=0)) / weight) if weight else None,
            ]
        )
    tagged = sum(
        k * joint.values(law[i].sum(axis=0))[2] for i, k in enumerate((0, -1, 1))
    )
    return {
        "mean_left_right_and_current": tidy(averaged),
        "mean_source_loss": round(float(1 - averaged[emitter]), 12),
        "mean_receiver_gain": round(float(averaged[1 - emitter]), 12),
        "pointer_current_correlation": round(float(tagged), 12),
        "pointer_probability_and_conditional_means": by_pointer,
    }


def checks(clock_embeddings):
    result = {}
    for emitter in (0, 1):
        choices = openings(emitter)
        models = {}
        for arm, authored in choices.items():
            zero = observer_law(authored, clock_embeddings[0])
            for reference in clock_embeddings[1:]:
                np.testing.assert_allclose(
                    observer_law(authored, reference), zero, atol=TOL, rtol=0
                )
            models[arm] = summaries(zero, emitter)
        direction = 1 if emitter == 0 else -1
        for arm in (
            "ordinary",
            "sharp_commit",
            "erased_pointer",
            "partial_x",
            "partial_y_rephased",
            "partial_y_then_fresh_commit",
        ):
            assert models[arm]["pointer_current_correlation"] == 0
        for arm in ("partial_y", "partial_reversed_y", "partial_x_rephased"):
            assert abs(models[arm]["pointer_current_correlation"]) == INTENSITY
            assert models[arm]["mean_receiver_gain"] == 0.5
            assert models[arm]["mean_left_right_and_current"][2] == 0
        assert (
            models["partial_y"]["pointer_current_correlation"] == -direction * INTENSITY
        )
        assert (
            models["partial_x_rephased"]["pointer_current_correlation"]
            == direction * INTENSITY
        )
        assert (
            models["partial_y"]["pointer_current_correlation"]
            == -models["partial_reversed_y"]["pointer_current_correlation"]
        )
        assert (
            models["partial_y"]["pointer_current_correlation"]
            == models["partial_y_then_old_sign"]["pointer_current_correlation"]
        )
        assert (
            models["coherent_positive"]["mean_left_right_and_current"][2] == direction
        )
        assert (
            models["coherent_negative"]["mean_left_right_and_current"][2] == -direction
        )
        result[str(emitter)] = models
    return result


def original_sign_audit():
    # Check sharp sign effects on a complete Hermitian test basis.
    tests = (joint.IDENTITY, joint.SWAP, joint.CURRENT, np.diag([1, -1]))
    for test in tests:
        for i, native in enumerate(P):
            for phase in (1, 1j):
                # The ancilla sharp probabilities do not depend on phase.
                sector = (1, phase)[i] * native
                np.testing.assert_array_equal(
                    sector.conj().T @ sector @ test, native @ test
                )
    flip = []
    for i in range(2):
        flip.append(
            sum(
                abs(pointer_weights(sign, joint.CURRENT)[1 - i, i]) ** 2
                for sign in SIGNS
            )
        )
    np.testing.assert_allclose(flip, [0.1, 0.1], atol=TOL, rtol=0)
    return {
        "cold_or_occupied_sharp_sign_same_for_both_phases": True,
        "old_register_error_after_partial_y_given_true_parity": tidy(np.array(flip)),
        "fresh_sharp_sign_error_on_true_parity": 0,
    }


def independent_dwell(bases, endpoints):
    reference_turn = formed.rotation((1, 8), ordinary.CAL_COUNT, 1)
    result = {}
    for i, (basis, endpoint) in enumerate(zip(bases, endpoints, strict=True)):
        prepared = (basis[:, 0] + basis[:, 1]) / np.sqrt(2)
        analyzers = [(basis[:, 0] + p * basis[:, 1]) / np.sqrt(2) for p in (1, -1j)]
        phase_step = np.angle(
            np.vdot(basis[:, 0], reference_turn @ basis[:, 0])
            / np.vdot(basis[:, 1], reference_turn @ basis[:, 1])
        )
        error = np.arcsin(2 * np.sqrt(2) * radius(SHOTS))
        age = {}
        for t in STOPS:
            at_stop = np.linalg.matrix_power(reference_turn, t) @ prepared
            p = [abs(np.vdot(read, at_stop)) ** 2 for read in analyzers]
            per_station = {}
            for s in STATIONS:
                rng = np.random.default_rng([s, 295157, i, t])
                bank = rng.binomial(SHOTS, p)
                phase = np.arctan2(*(2 * bank / SHOTS - 1)[::-1])
                assert abs(phase - phase_step * t) < error
                per_station[str(s)] = {
                    "X_Y_counts": bank.tolist(),
                    "radians": round(float(phase), 12),
                }
            age[str(t)] = per_station
        result[str(endpoint[0])] = {
            "stops": age,
            "local_turn_phase": round(float(phase_step), 12),
            "phase_halfwidth_radians": round(float(error), 12),
            "retained_delay_4_minus_1": {
                s: round(age["4"][s]["radians"] - age["1"][s]["radians"], 12)
                for s in age["4"]
            },
        }
    return result


def read_port(pops, word, date, seed, embeddings):
    result = {}
    for emitter, pop in enumerate(pops):
        modes = openings(emitter)
        result[str(emitter)] = {}
        for pause in WAITS:
            readings = {}
            for t in STOPS:
                n = word[t - 1].bit_count()
                outcomes = {}
                for k, (arm, after) in enumerate(modes.items()):
                    seen = after if t > pause else modes["ordinary"]
                    exact = observer_law(seen, embeddings[n])
                    p = np.r_[exact.ravel() * pop[1], pop[[0, 2]]]
                    banks = {}
                    for s in STATIONS:
                        rng = np.random.default_rng(
                            [s, date, seed, emitter, pause, t, k]
                        )
                        raw = counts(rng, p, SHOTS)
                        np.testing.assert_array_less(
                            abs(raw / SHOTS - p), radius(SHOTS)
                        )
                        # Preserve all bins, using sparse records to keep zero
                        # branches from dominating the on-disk evidence.
                        banks[str(s)] = [
                            [int(i), int(raw[i])] for i in np.flatnonzero(raw)
                        ]
                    outcomes[arm] = banks
                cold = np.zeros(74)
                cold[72] = 1
                outcomes["source_removed"] = {}
                for s in STATIONS:
                    bank = counts(
                        np.random.default_rng(
                            [s, date, seed, emitter, pause, t, 295171]
                        ),
                        cold,
                        SHOTS,
                    )
                    np.testing.assert_array_equal(np.flatnonzero(bank), [72])
                    outcomes["source_removed"][str(s)] = [[72, int(bank[72])]]
                readings[str(t)] = {
                    "ordinary_count": n,
                    "books_sparse_bin_counts": outcomes,
                }
            result[str(emitter)][str(pause)] = readings
    return result


def acquire():
    topology, archive, *_ = ordinary.closed.enroll()
    endpoints = (ordinary.SOURCE, ordinary.PICKUP)
    by_row = {row["row"]: i for i, row in enumerate(topology["enrolled_owners"])}
    refs = [retained.local_clock(row, (1, 8), 295161) for row, _ in endpoints]
    bases = [basis for basis, _ in refs]
    np.testing.assert_array_equal(*bases)
    ports, _ = heat.contact(topology, by_row, *endpoints)
    turns = [formed.rotation(ports, n, 1) for n in range(9)]
    reserve = joint.retained_sharp_all_counts(bases, turns)
    embeddings = joint.local_port_embedding(bases[0], turns)
    plateau = checks(embeddings)
    earlier = json.loads(delayed.OUT.read_text())
    held = {item["date"]: item["books"] for item in earlier["held_dates"]}
    dated = []

    def record(**datum):
        if datum["lag"]:
            return
        date = datum["start"]
        populations = [
            abs(
                basis.conj().T
                @ ordinary.get_stock(topology, datum, by_row[row], port, 1)
            )
            ** 2
            for basis, (row, port) in zip(bases, endpoints, strict=True)
        ]
        data = {}
        for seed, history in held[date].items():
            word = history["complete_gateway_word"]
            assert len(word) == 64
            data[seed] = {
                "complete_ordinary_word": word,
                "held_apertures": read_port(
                    populations, word, date, int(seed), embeddings
                ),
            }
        dated.append(
            {
                "date": date,
                "formed_rung_laws": tidy(np.array(populations)),
                "books": data,
            }
        )

    replay = ordinary.routes.run(
        tuple(n - 1 for n in sorted(held)),
        topology=topology,
        source=archive,
        record_booking=record,
    )
    return {
        "design_sha256": digest(HERE / "DESIGN.md"),
        "joint_aperture_sha256": digest(joint.OUT),
        "long_native_source_sha256": digest(delayed.OUT),
        "archive_comparison_and_terminal_bits": [
            replay["original_distinct_comparison_bits_checked"],
            replay["original_terminal_bits_checked"],
        ],
        "independent_local_reference_clocks": [c for _, c in refs],
        "independently_read_local_dwell": independent_dwell(bases, endpoints),
        "local_turn_reserve_support": reserve,
        "sign_equivalence_and_old_tag_calibration": original_sign_audit(),
        "conditional_laws_at_opening": plateau,
        "auxiliary_and_sharp_sign_bin_keys": ["absent", "negative", "positive"],
        "joint_bin_shape": [3, 3, 2, 2, 2],
        "next_bins_after_joint_are_ground_and_two_rung_refusals": True,
        "shots_per_bank": SHOTS,
        "phase_sensitive_pointer_strength": INTENSITY,
        "current_gain_after_local_occupation_pointers": joint.COHERENCE,
        "held_dates": dated,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    data = json.dumps(acquire(), separators=(",", ":"), allow_nan=False) + "\n"
    if parser.parse_args().write:
        OUT.write_text(data)
    elif OUT.read_text() != data:
        raise SystemExit("Before-sign current records differ from replay")
    print("Verified the same-word before-sign control, dwell and joint records")
