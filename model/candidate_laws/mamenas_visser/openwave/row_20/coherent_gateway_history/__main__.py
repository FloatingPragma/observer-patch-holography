"""Audit a coherent ordinary gateway history and its local energy records."""

import argparse
import json
from pathlib import Path

import numpy as np

from ...observer_atlas.smart_batch.records import counts, digest, radius
from ..formed_source_work import __main__ as formed
from ..ordinary_loop_pickup import __main__ as ordinary
from ..phase_even_work_pickup import __main__ as heat

HERE = Path(__file__).parent
OUT = HERE / "records.json"
SEEDS = (235151, 235163)
ARMS = ("formed", "phase_plus", "phase_minus", "source_blank")
HISTORY = 20
READINGS = (1, 4, 8, 20)
SHOTS = 2**18
TOL = 2e-12
RUNG = np.arange(3)
EXITS = np.arange(-2, 3)


def rounded(x):
    return np.round(x, 12).tolist()


def gateway(left, right, uniforms):
    prob, _ = ordinary.count_law(left, right)
    word = int((uniforms < prob) @ (1 << np.arange(8)))
    return word, word.bit_count()


def stock_at_cut(topology, datum, indices, sectors):
    return np.array(
        [
            [
                ordinary.get_stock(topology, datum, i, p, int(t))
                for p, t in enumerate(tags)
            ]
            for i, tags in zip(indices, sectors, strict=True)
        ],
        dtype=complex,
    )


def before_receiver_coupling(stocks, tags, draws, turns, order):
    """Perform one owner's ordinary internal bookings, with no audit projectors."""
    for j in order:
        p, q = ordinary.law.LABELLING[j]
        u, v = tags[p], tags[q]
        overlap = abs(np.vdot(stocks[p], stocks[q])) ** 2 if u == v else 0
        n = int(np.count_nonzero(draws[j] < np.clip((1 - overlap) / 2, 0, 1)))
        stocks[p] = turns[j, n, u] @ stocks[p]
        stocks[q] = turns[j, n, v] @ stocks[q]


def receiver_controls(
    initial, own_tags, incoming, turns, gate_turns, start, internal, word
):
    """Run the pickup from the transcript alone, after the source was removed."""
    material = initial.copy()
    states = []
    for lag, byte in enumerate(word):
        if lag:
            order = range(30) if (start - 1 + lag) % 2 == 0 else range(29, -1, -1)
            before_receiver_coupling(material, own_tags, internal[lag], turns, order)
        material[incoming] = gate_turns[byte.bit_count()] @ material[incoming]
        states.append(material.copy())
    return np.array(states)


def coherent_readouts(ray, basis):
    line = basis.conj().T @ ray
    probabilities = abs(line) ** 2
    witness = np.array([(line[0] + p * line[2]) / np.sqrt(2) for p in (1, 1j)])
    return probabilities, abs(witness) ** 2


def terminal_words(material, draws):
    rates = np.clip(1 - abs(np.asarray(material)[..., 0]) ** 2, 0, 1)
    return (draws < rates[:, None, :]) @ (1 << np.arange(12))


def history(initial, sectors, ports, bases, rotations, start, seed):
    # Memories remain coherent before the final projective read on these copies.
    rng = np.random.default_rng([seed, start, ports[0]])
    internal = rng.random((HISTORY, 2, 30, 8))
    external = rng.random((HISTORY, 8))
    turns, gate_turns = rotations
    donor, pickup = ports
    ongoing = initial.copy()
    pickup_material = []
    donor_ray = []
    word = []
    for lag in range(HISTORY):
        if lag:
            order = range(30) if (start - 1 + lag) % 2 == 0 else range(29, -1, -1)
            for end in range(2):
                before_receiver_coupling(
                    ongoing[end], sectors[end], internal[lag, end], turns, order
                )
        byte, n = gateway(ongoing[0, donor], ongoing[1, pickup], external[lag])
        word.append(byte)
        ongoing[0, donor] = gate_turns[n] @ ongoing[0, donor]
        ongoing[1, pickup] = gate_turns[n] @ ongoing[1, pickup]
        pickup_material.append(ongoing[1].copy())
        donor_ray.append(ongoing[0, donor].copy())
    arguments = (
        initial[1],
        sectors[1],
        pickup,
        turns,
        gate_turns,
        start,
        internal[:, 1],
    )
    shadow = receiver_controls(*arguments, word)
    parked = receiver_controls(*arguments, [0] * HISTORY)
    terminal_draws = rng.random((HISTORY, 2, 12))
    observed = terminal_words(pickup_material, terminal_draws)
    np.testing.assert_array_equal(observed, terminal_words(shadow, terminal_draws))
    parked_words = terminal_words(parked, terminal_draws)
    initial_rungs = [
        coherent_readouts(ray, b)[0]
        for ray, b in zip((initial[0, donor], initial[1, pickup]), bases, strict=True)
    ]
    results = {}
    for stop in READINGS:
        pickup_law = coherent_readouts(pickup_material[stop - 1][pickup], bases[1])
        shadow_law = coherent_readouts(shadow[stop - 1, pickup], bases[1])
        paused_law = coherent_readouts(parked[stop - 1, pickup], bases[1])
        assert all(
            np.array_equal(a, b) for a, b in zip(pickup_law, shadow_law, strict=True)
        )
        source_law = coherent_readouts(donor_ray[stop - 1], bases[0])
        results[str(stop)] = {
            "source_loss_mean_rungs": round(
                float((initial_rungs[0] - source_law[0]) @ RUNG), 12
            ),
            "live_pickup_gain_mean_rungs": round(
                float((pickup_law[0] - initial_rungs[1]) @ RUNG), 12
            ),
            "pickup_read_law_and_two_phase_probabilities": [
                rounded(x) for x in pickup_law
            ],
            "parked_pickup_read_law_and_phase_probabilities": [
                rounded(x) for x in paused_law
            ],
            "source_rung_counts": counts(rng, source_law[0], SHOTS).tolist(),
            "live_rung_counts": counts(rng, pickup_law[0], SHOTS).tolist(),
            "shadow_rung_counts": counts(rng, shadow_law[0], SHOTS).tolist(),
            "live_phase_counts": rng.binomial(
                SHOTS, np.clip(pickup_law[1], 0, 1)
            ).tolist(),
            "shadow_phase_counts": rng.binomial(
                SHOTS, np.clip(shadow_law[1], 0, 1)
            ).tolist(),
        }
    return {
        "live_gateway_word": word,
        "live_and_transplanted_receiver_words": observed.tolist(),
        "parked_receiver_words": parked_words.tolist(),
        "records": results,
    }


def signed_balance(initial, pickup, bases, gate_turns, seed):
    """Couple the two private energy books by the common comparator only."""
    _, weights = ordinary.count_law(initial, pickup)
    source_rungs = abs(bases[0].conj().T @ initial) ** 2
    pickup_rungs = abs(bases[1].conj().T @ pickup) ** 2
    joint = np.zeros((5, 5))
    deltas = heat.GAIN
    debit = ordinary.COLD_STORE - np.arange(ordinary.LEVELS)
    for n, turn in enumerate(gate_turns):
        source, receiver = [
            heat.local_tables(
                placement, basis.conj().T @ turn @ basis, ordinary.COLD_STORE
            )
            for basis, placement in zip(
                bases, (source_rungs, pickup_rungs), strict=True
            )
        ]
        np.testing.assert_array_equal(source * (deltas != debit), 0)
        np.testing.assert_array_equal(receiver * (deltas != debit), 0)
        local_loss = [np.sum(source * (deltas == -loss)) for loss in EXITS]
        local_gain = [np.sum(receiver * (deltas == gain)) for gain in EXITS]
        joint += weights[n] * np.outer(local_loss, local_gain)
    banks = {}
    energy_checks = {}
    for station in SEEDS:
        rng = np.random.default_rng([station, *seed, 235211])
        sample = counts(rng, joint, SHOTS)
        np.testing.assert_array_less(abs(sample / SHOTS - joint), radius(SHOTS))
        banks[str(station)] = sample.tolist()
        energy_checks[str(station)] = [
            counts(rng, p, SHOTS).tolist() for p in (source_rungs, pickup_rungs)
        ]
    return {
        "signed_loss_gain_axes": [EXITS.tolist(), EXITS.tolist()],
        "source_receiver_reserve_out_axes": [
            (ordinary.COLD_STORE + EXITS).tolist(),
            (ordinary.COLD_STORE - EXITS).tolist(),
        ],
        "raw_joint_probability": rounded(joint),
        "raw_source_loss_and_pickup_gain_probability": round(
            float(joint[3:, 3:].sum()), 12
        ),
        "raw_joint_counts": banks,
        "separate_entry_rung_checks_source_receiver": energy_checks,
        "corrected_joint_rungs": [0, 0],
    }


def releases(native, port, basis):
    coeffs = basis.conj().T @ native[port]
    output = {"formed": native[port], "source_blank": basis[:, 0]}
    for name, phase in zip(ARMS[1:3], (1j, -1j), strict=True):
        new = basis @ (coeffs * [1, 1, phase])
        np.testing.assert_allclose(
            abs(basis.conj().T @ new) ** 2, abs(coeffs) ** 2, rtol=0, atol=TOL
        )
        output[name] = new
    return output


def acquire():
    topology, archive, ranges, by_row, endpoints = heat.load_circuit()
    near = (ordinary.SOURCE, endpoints["near"])
    (active_ports, gateway_id) = heat.contact(topology, by_row, *near)
    assert gateway_id[1]
    assert ordinary.PICKUP == endpoints["near"]
    owners = topology["enrolled_owners"]
    indices = [by_row[row] for row, _ in near]
    tags = np.array(
        [[(owners[i]["sector_word"] >> p) & 1 for p in range(12)] for i in indices]
    )
    ports = tuple(port for _, port in near)
    assert [s[p] for s, p in zip(tags, ports, strict=True)] == [1, 1]
    charts = [ordinary.chart(owners[i], 1) for i in indices]
    rotations = (
        np.array(
            [
                [[formed.rotation(e, n, k) for k in range(2)] for n in range(9)]
                for e in ordinary.law.LABELLING
            ]
        ),
        [formed.rotation(active_ports, n, 1) for n in range(9)],
    )
    dates = json.loads(ordinary.held.DESIGN.read_text())["held_parked_sweeps"]
    panels = []
    local_clocks = {}
    clock_ports = {
        name: by_row[endpoint[0]]
        for name, endpoint in {"source": ordinary.SOURCE, **endpoints}.items()
    }

    def booking(**datum):
        date = datum["start"]
        reading = 1 + datum["lag"]
        if reading in READINGS:
            local_clocks.setdefault(str(date), {})[str(reading)] = {
                name: round(float(datum["clocks"][i]), 12)
                for name, i in clock_ports.items()
            }
        if reading != 1:
            return
        original = stock_at_cut(topology, datum, indices, tags)
        directions = {}
        for direction in (0, 1):
            order = slice(None, None, 1 - 2 * direction)
            pair, marking = original[order], tags[order]
            chart = [b for b, _ in charts[order]]
            source, receiver = ports[order]
            panels_by_arm = {}
            source_arms = releases(pair[0], source, chart[0])
            for i, name in enumerate(ARMS):
                setup = pair.copy()
                setup[0, source] = source_arms[name]
                setup[1, receiver] = chart[1][:, 0]
                ledger = signed_balance(
                    setup[0, source],
                    setup[1, receiver],
                    chart,
                    rotations[1],
                    [date, direction, i],
                )
                panels_by_arm[name] = {
                    "entry_signed_work": ledger,
                    "coherent_readouts": {
                        str(seed): history(
                            setup,
                            marking,
                            (source, receiver),
                            chart,
                            rotations,
                            date,
                            seed,
                        )
                        for seed in SEEDS
                    },
                }
            for seed in SEEDS:
                even = panels_by_arm["phase_plus"]["coherent_readouts"][str(seed)]
                odd = panels_by_arm["phase_minus"]["coherent_readouts"][str(seed)]
                assert even["parked_receiver_words"] == odd["parked_receiver_words"]
            directions[("forward", "reciprocal")[direction]] = panels_by_arm
        panels.append({"date": date, "directions": directions})

    replay = ordinary.routes.run(
        tuple(d - 1 for d in dates),
        topology=topology,
        source=archive,
        record_booking=booking,
    )
    return {
        "design_sha256": digest(HERE / "DESIGN.md"),
        "formed_source_packet_sha256": digest(formed.OUT),
        "custody_sha256": replay["fetched_records_sha256"],
        "archive_comparison_and_terminal_bits": [
            replay["original_distinct_comparison_bits_checked"],
            replay["original_terminal_bits_checked"],
        ],
        "history_sweeps": HISTORY,
        "native_receiver_terminal_bits_matched": len(dates)
        * 2
        * len(ARMS)
        * len(SEEDS)
        * HISTORY
        * 2
        * 12,
        "source_receiver_forward": near,
        "calibrated_marked_references": [card for _, card in charts],
        "independent_ranges": ranges,
        "ordinary_local_repair_clock_reads": local_clocks,
        "stops": READINGS,
        "starts_per_count_bank": SHOTS,
        "held_dates": panels,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    serialized = json.dumps(acquire(), allow_nan=False, separators=(",", ":")) + "\n"
    if parser.parse_args().write:
        OUT.write_text(serialized)
    elif serialized != OUT.read_text():
        raise SystemExit("The coherent native history differs from its receipt")
    print("Verified both coherent gateway histories and prereport signed work")
