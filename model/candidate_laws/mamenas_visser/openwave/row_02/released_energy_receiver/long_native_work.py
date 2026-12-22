"""Test native contact work with independently ranged clock lines on held material."""

import argparse
from hashlib import sha256
import json
from math import log, sqrt
from pathlib import Path

import numpy as np
from sympy import Matrix, expand, sqrt as exact_sqrt

from model.candidate_laws.mamenas_visser import candidate as law
from model.experiments.mamenas_visser_formation import dynamic_slice as formation

from ... import clock_readout
from ...row_11.large_slice.lepton_search import composed_clock as clock
from ...row_11.large_slice.same_arrival_recoil import energy
from ...row_22.archive_phase.measure import center_excerpt, replay_center


RECEIPT = Path(__file__).with_name("long-native-work.json")
STOPS = (48, 500, 1000)
SEEDS = (230573, 230597)
SHOTS = 2**28
FAMILY = 2048
SATURATED = 4
TOL = 1e-11
RUNGS = energy.SITES % 3
TOTAL_LINE_WORDS, TOTAL_LINE_INDEX = np.unique(
    np.column_stack(
        [(RUNGS * (energy.SECTORS == sector)).sum(axis=1) for sector in range(2)]
    ),
    axis=0,
    return_inverse=True,
)


def rotation_axis(block):
    antisymmetric = block.real - block.real.T
    axis = antisymmetric[[2, 0, 1], [1, 2, 0]]
    assert np.linalg.norm(axis) > 0.01
    return axis / np.linalg.norm(axis)


def exact_axes():
    golden = (1 + exact_sqrt(5)) / 2

    def coordinate(value):
        magnitude = abs(value)
        exact = {0: 0, 1: 1}.get(magnitude)
        if exact is None:
            exact = golden if magnitude > 1 else golden - 1
        assert abs(float(exact) - magnitude) < TOL
        return exact if value >= 0 else -exact

    axes = []
    for frame in law.port_vectors():
        vectors = [Matrix([coordinate(value) for value in row]) for row in frame]
        axes.append(
            {
                (p, q): vectors[p]
                + vectors[q]
                + exact_sqrt(2) * vectors[p].cross(vectors[q]) / 2
                for p, q in law.LABELLING
            }
        )
    return axes


def paths(excerpt, mark):
    counts = np.frombuffer(bytes.fromhex(excerpt["banks_hex"]), dtype=np.uint8)
    counts = np.array([mask.bit_count() for mask in range(256)])[counts.reshape(-1, 33)]
    saturated = counts[:, :30] >= SATURATED
    seams = tuple(law.LABELLING)
    exact = exact_axes()
    neighbors = {
        p: sorted(q if p == r else r for r, q in seams if p in (r, q))
        for p in range(12)
    }
    rows = []
    for relay in neighbors[mark]:
        for receiver in neighbors[relay]:
            if receiver == mark:
                continue
            edges = (tuple(sorted((mark, relay))), tuple(sorted((relay, receiver))))
            slots = [seams.index(edge) for edge in edges]
            matched = saturated[:, slots].all(axis=1)
            turns = tuple(formation.rotation(*edge, SATURATED) for edge in edges)
            axis_cross = []
            for sector, formulas in zip((slice(0, 3), slice(3, 6)), exact, strict=True):
                first, second = (rotation_axis(turn[sector, sector]) for turn in turns)
                symbolic = [formulas[edge] for edge in edges]
                for measured, expression in zip((first, second), symbolic, strict=True):
                    np.testing.assert_allclose(
                        np.cross(measured, np.asarray(expression, dtype=float).ravel()),
                        0,
                        atol=TOL,
                        rtol=0,
                    )
                assert any(
                    expand(coordinate) != 0
                    for coordinate in symbolic[0].cross(symbolic[1])
                )
                axis_cross.append(float(np.linalg.norm(np.cross(first, second))))
            assert min(axis_cross) > 0.05
            rows.append(
                {
                    "ports": (mark, relay, receiver),
                    "edges": edges,
                    "archived_same_sweep_bookings": [
                        int(matched[:500].sum()),
                        int(matched[500:].sum()),
                    ],
                    "rotation_axis_cross_norm_clear_marked": axis_cross,
                    "closing_seam": receiver in neighbors[mark],
                }
            )
    return rows


def spectral_event_law(frames, turns, case):
    """Columns are prepared source lines and rows are signed terminal outcomes."""
    basis = energy.restrict(energy.tensor(frames))
    incoming = basis[:, energy.STARTS]
    operations = list(energy.booked_operations(turns))
    # Even on the parked control the two signs retain their own instruments.
    waves = [incoming]
    for index, (_, plus, minus, rotation) in enumerate(
        operations[: 1 if case == "first_contact" else 2]
    ):
        negative = minus if case == "parked" else rotation @ minus
        channels = (plus, negative)
        if case in ("aligned", "alignment_work_read") and index == 1:
            identity = np.eye(6)
            relay = frames[2] @ frames[1].conj().T
            transport = energy.restrict(energy.tensor((identity, relay, identity)))
            stops = (transport,)
            if case == "alignment_work_read":
                # Read the total dial while pooling its degenerate allocations.
                spaces = [
                    basis[:, TOTAL_LINE_INDEX == word]
                    for word in range(len(TOTAL_LINE_WORDS))
                ]
                stops = tuple(space @ (space.conj().T @ transport) for space in spaces)
            channels = tuple(
                transport.conj().T @ operation @ stop
                for stop in stops
                for operation in channels
            )
        waves = [channel @ wave for wave in waves for channel in channels]
    probabilities = abs(np.stack([basis.conj().T @ wave for wave in waves])) ** 2
    np.testing.assert_allclose(probabilities.sum(axis=(0, 1)), 1, atol=TOL, rtol=0)
    return probabilities.transpose(2, 0, 1)


def measured_starts(rng, probability, population, selected, forward_gain=None):
    outcomes = population[:, None, None] * probability
    outcomes = np.maximum(outcomes, 0)
    counts = rng.multinomial(SHOTS, outcomes.ravel() / outcomes.sum()).reshape(
        outcomes.shape
    )
    radius = sqrt(log(2 * FAMILY / 0.01) / (2 * SHOTS))
    result = {}
    for name, mask in selected.items():
        flags = np.broadcast_to(mask[:, None, :], counts.shape)
        hits = int(counts[flags].sum())
        exact = float(outcomes[flags].sum())
        assert abs(hits / SHOTS - exact) <= radius
        result[name] = {
            "count": hits,
            "forecast": exact,
            "interval_99": [
                max(0.0, hits / SHOTS - radius),
                min(1.0, hits / SHOTS + radius),
            ],
        }
    if forward_gain is not None:
        by_word = counts.reshape(len(population), 2, len(TOTAL_LINE_WORDS), 2, -1).sum(
            axis=(1, 3, 4)
        )
        hits = int(by_word[forward_gain].sum())
        result["positive_forward_frame_work_dial"] = {
            "count": hits,
            "interval_99": [
                max(0.0, hits / SHOTS - radius),
                min(1.0, hits / SHOTS + radius),
            ],
        }
    return {
        "summary": result,
        "nonzero_bins": energy.deposit(counts),
        "shape": counts.shape,
    }


def station(rng, route, held):
    turns = tuple(formation.rotation(*edge, SATURATED) for edge in route["edges"])
    frames, _, measurements = clock.phase_calibration(
        (turns[0], turns[0], turns[1]), rng
    )
    ranges = []
    for row in measurements:
        low, high = clock_readout.angle_read(row["banks"], FAMILY)
        row["interval_99"] = [-high, -low]
        ranges.append((-high, -low))
    gaps = np.asarray(ranges).reshape(3, 2, 2)
    for sector in range(2):
        assert max(gaps[:, sector, 0]) < min(gaps[:, sector, 1])
        assert min(gaps[:, sector, 0]) > 0

    terminals = gaps[np.arange(3), energy.SECTORS] * RUNGS[:, :, None]
    terminal_energy = terminals.sum(axis=1)
    forward_gain = (TOTAL_LINE_WORDS @ gaps[:, :, 0].min(axis=0))[
        None, :
    ] > terminal_energy[energy.STARTS, None, 1]
    delta_lower = terminal_energy[None, :, 0] - terminal_energy[energy.STARTS, None, 1]
    delta_upper = terminal_energy[None, :, 1] - terminal_energy[energy.STARTS, None, 0]
    positive = delta_lower > 0
    negative = delta_upper < 0
    arrived = np.broadcast_to(energy.MARK == 2, positive.shape)
    masks = {
        "arrival_C": arrived,
        "positive_change": positive,
        "negative_change": negative,
        "arrival_C_with_positive_change": arrived & positive,
    }
    laws = {
        case: spectral_event_law(frames, turns, case)
        for case in (
            "first_contact",
            "active",
            "parked",
            "aligned",
            "alignment_work_read",
        )
    }
    for key in ("positive_change", "negative_change", "arrival_C"):
        assert np.sum(laws["first_contact"] * masks[key][:, None, :]) < TOL
    for key in ("positive_change", "negative_change"):
        assert np.sum(laws["aligned"] * masks[key][:, None, :]) < TOL
    np.testing.assert_allclose(
        np.sum(laws["aligned"] * arrived[:, None, :], axis=(1, 2)),
        0.25,
        atol=TOL,
        rtol=0,
    )
    output = {}
    for sweep in STOPS:
        source_frame = frames[0][3:, 3:]
        marked = held[sweep][route["ports"][0]]
        population = np.diag(source_frame.conj().T @ marked @ source_frame).real
        np.testing.assert_allclose(population.sum(), 1, atol=TOL, rtol=0)
        arms = {
            name: measured_starts(
                rng,
                probabilities,
                population,
                masks,
                forward_gain if name == "alignment_work_read" else None,
            )
            for name, probabilities in laws.items()
        }
        for name in ("active", "alignment_work_read"):
            assert (
                arms[name]["summary"]["arrival_C_with_positive_change"]["interval_99"][
                    0
                ]
                > 0
            )
        output[sweep] = {
            "measured_input_line_probabilities": population.tolist(),
            "arms": arms,
        }
    return {"seam_clocks": measurements, "by_sweep": output}


def run(center, topology):
    excerpt = center_excerpt(center, topology)
    sectors, held = replay_center(excerpt)
    (mark,) = np.flatnonzero(sectors)
    candidates = paths(excerpt, int(mark))
    # Select by native addresses and early booking eligibility before reading
    # the held source's orbital or collecting any of the new outcomes.
    qualified = [r for r in candidates if r["archived_same_sweep_bookings"][0]]
    selected = [
        next(r for r in qualified if r["closing_seam"] == closed)
        for closed in (True, False)
    ]
    for route in selected:
        assert route["archived_same_sweep_bookings"][1] > 0
    return {
        "owner": excerpt["owner"],
        "reported_archive_sweeps": 1000,
        "center_records_sha256": sha256(center.read_bytes()).hexdigest(),
        "center_replayed_detector_bits": 24000,
        "topology_sha256": excerpt["topology_source_digest"],
        "shots_per_bank": SHOTS,
        "counting_family": FAMILY,
        "seeds": SEEDS,
        "candidate_paths": candidates,
        "endpoint_line_coordinates": clock.SITES,
        "work_read_line_words_clear_then_marked": TOTAL_LINE_WORDS.tolist(),
        "selected": [
            {
                **route,
                "stations": [
                    station(np.random.default_rng([seed, *route["ports"]]), route, held)
                    for seed in SEEDS
                ],
            }
            for route in selected
        ],
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("center", type=Path)
    parser.add_argument("topology", type=Path)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    result = json.loads(
        json.dumps(run(args.center, args.topology)),
        parse_float=lambda x: float(f"{float(x):.10g}")
        if abs(float(x)) >= 1e-13
        else 0.0,
    )
    payload = json.dumps(result, separators=(",", ":"), allow_nan=False) + "\n"
    if args.write:
        RECEIPT.write_text(payload)
    elif RECEIPT.read_text() != payload:
        raise ValueError("The native work comparison differs from the stored receipt")
    print("Verified the 1,000-sweep history and both native contact work comparisons.")
