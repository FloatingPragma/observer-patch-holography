"""Paired source interventions and held clocked receiver traces on a marked pair."""

import json

import numpy as np

from ...lepton_search import shared_spectators as lab
from ...lepton_search.spectator_work_meter import enrolled


def fit_traces(time, readings, design):
    best = None
    for period in design["periods_in_visits"]:
        for decay in design["decays_in_visits"]:
            phase = 2 * np.pi * time / period
            basis = np.stack([np.cos(phase), np.sin(phase)], axis=-1) * np.exp(
                -time[..., None] / decay
            )
            train = basis[:8].reshape(-1, 2)
            target = readings[:8, :, 0].ravel()
            coeff = np.linalg.lstsq(train, target, rcond=None)[0]
            predicted = basis @ coeff
            gain = 2 * predicted[..., None] * readings - predicted[..., None] ** 2
            score = gain[:8, :, 0].mean()
            if best is None or score > best[0]:
                best = score, period, decay, coeff, gain[8:].mean(axis=(0, 1))
    score, period, decay, coeff, gains = best
    return {
        "period_visits": period,
        "decay_visits": decay,
        "coefficients": coeff.tolist(),
        "training_gain": float(score),
        "held_mse_gains_odd_even_exact": gains.tolist(),
        "positive_on_all_three": bool(np.all(gains > 0)),
    }


def test(design):
    owners, words, _, digest = enrolled()
    assert digest == design["archive"] and list(lab.ROWS) == design["rows"]
    src, peer = lab.PORTS
    sectors = words[:, None] >> np.arange(12) & 1
    assert sectors[1, peer] == sectors[1, 2] == 1
    target = lab.law.LABELLING.index((2, peer))
    parked = lab.law.LABELLING.index((src, 9))
    clock_port = design["reference_clock_port"]
    pairs = [*lab.law.LABELLING, lab.PORTS]
    turns = np.array(
        [[lab.sim.rotation(*pair, k).real for k in range(9)] for pair in pairs]
    )
    turns = np.stack([turns[:, :, :3, :3], turns[:, :, 3:, 3:]], axis=2)
    capture = json.loads(lab.RECEIPT.read_bytes())["capture"]
    starts = [date - 1 for date in design["park_sweeps_one_based"]]
    # Ordinary / parked and their two paired contact-off controls.
    rays = np.zeros((4, 2, 12, 3))
    rays[..., 0] = 1
    trials = []
    first = None
    clock = np.zeros(2)
    origin = np.zeros(2)
    checks = []
    for t in range(1000):
        if t in starts:
            rays[1:] = rays[0]
            clock[1] = clock[0]
            first = t
            trial = {"park_sweep": t + 1, "trace": []}
            trials.append(trial)
        elapsed = t - first if first is not None else -1
        clock_start = clock.copy()
        archive_masks = np.empty((2, 30), np.uint8)
        for j in range(30) if t % 2 == 0 else reversed(range(30)):
            a, b = lab.law.LABELLING[j]
            overlap = (rays[:, :, a] * rays[:, :, b]).sum(axis=2) * (
                sectors[:, a] == sectors[:, b]
            )
            prob = np.clip((1 - overlap**2) / 2, 0, 1)
            draws = lab.DRAW(t, lab.sim.INTERNAL, j, owners, 8)
            bits = draws < prob[..., None]
            count = bits.sum(axis=2)
            archive_masks[:, j] = np.packbits(bits[0], axis=1, bitorder="little")[:, 0]
            if clock_port in (a, b):
                rung = np.minimum(count[:2, 1], 4) / 2
                clock += np.sqrt(rung * (4 + rung) / 12)
            if j == target and 0 <= elapsed <= 16:
                np.testing.assert_array_equal(bits[2, 1], bits[3, 1])
                np.testing.assert_array_equal(prob[2, 1], prob[3, 1])
                if elapsed == 0:
                    np.testing.assert_array_equal(bits[0, 1], bits[1, 1])
                else:
                    actual, alt = bits[:2, 1]
                    record = {
                        "lag": elapsed,
                        "receiver_visits": float(clock_start[0] - origin[0]),
                        "parked_receiver_visits": float(clock_start[1] - origin[1]),
                        "ordinary_and_parked_sign_banks": np.packbits(
                            [actual, alt], axis=1, bitorder="little"
                        )[:, 0].tolist(),
                        "paired_scalar_effect": float(
                            -2 / 3 * (prob[1, 1] - prob[0, 1])
                        ),
                    }
                    trial["trace"].append(record)
            for port in (a, b):
                before = rays[:, :, port].copy()
                rays[:, :, port] = (
                    turns[j, count, sectors[:, port]] @ before[..., None]
                )[..., 0]
                if j == parked and port == src and elapsed == 0:
                    rays[[1, 3], 0, port] = before[[1, 3], 0]
        overlap = (rays[:, 0, src] * rays[:, 1, peer]).sum(axis=1)
        shared_bits = (
            lab.DRAW(t, lab.sim.EXTERNAL, 1, (owners[0],), 8)[0]
            < ((1 - overlap**2) / 2)[:, None]
        )
        gateway_turn = turns[30, shared_bits.sum(axis=1), 1]
        for i, port in enumerate((src, peer)):
            old = rays[:, i, port].copy()
            rays[:, i, port] = (gateway_turn @ old[..., None])[..., 0]
            if i == 1:
                rays[2:, i, port] = old[2:]
        if elapsed == 0:
            origin = clock.copy()
        key = f"sign{t + 1}"
        if key in capture:
            bank = np.frombuffer(bytes.fromhex(capture[key]), "u1").reshape(2, 33)
            np.testing.assert_array_equal(bank[:, :30], archive_masks)
            byte = int(np.packbits(shared_bits[0], bitorder="little")[0])
            np.testing.assert_array_equal(bank[:, 31], [byte, byte])
        key = f"click{t + 1}"
        if key in capture:
            draws = lab.DRAW(t, lab.sim.READER, 0, owners, 24).reshape(2, 2, 12)
            bits = draws < (1 - rays[0, :, :, 0] ** 2)[:, None, :]
            raw = np.frombuffer(bytes.fromhex(capture[key]), "<u2").reshape(2, 2)
            np.testing.assert_array_equal(bits @ (1 << np.arange(12)), raw)
            checks.append(t + 1)
    assert len(trials) == 16 and all(len(trial["trace"]) == 16 for trial in trials)
    time = np.array(
        [[rec["receiver_visits"] for rec in trial["trace"]] for trial in trials]
    )
    parked_time = np.array(
        [[rec["parked_receiver_visits"] for rec in trial["trace"]] for trial in trials]
    )
    held_clock_offsets = np.abs(parked_time[8:] - time[8:])
    exact = np.array(
        [[rec["paired_scalar_effect"] for rec in trial["trace"]] for trial in trials]
    )
    words = np.array(
        [
            [rec["ordinary_and_parked_sign_banks"] for rec in trial["trace"]]
            for trial in trials
        ],
        dtype="u1",
    )
    bits = np.unpackbits(words[..., None], axis=-1, bitorder="little")

    def scalar_readings(bits, mean):
        deltas = bits[:, :, 1].astype(float) - bits[:, :, 0]
        return np.stack(
            [-2 / 3 * deltas[..., i::2].mean(axis=-1) for i in range(2)] + [mean],
            axis=-1,
        )

    readings = scalar_readings(bits, exact)
    injection = 0.20 * np.exp(-time / 32) * np.cos(2 * np.pi * time / 12)
    positive = np.random.default_rng(0x645303).random((*time.shape, 8))
    controls = np.stack(
        [positive < 0.25, positive < (0.25 + injection)[..., None]], axis=2
    )
    planted = fit_traces(time, scalar_readings(controls, -2 / 3 * injection), design)
    blank = fit_traces(time, np.zeros_like(readings), design)
    assert (
        planted["positive_on_all_three"]
        and planted["period_visits"] == 12
        and not blank["positive_on_all_three"]
    )
    changed = np.sum(np.any(bits[:, :, 0] != bits[:, :, 1], axis=-1), axis=-1)
    return {
        "archive_check_sweeps_for_terminals": checks,
        "archive_check_sweeps_for_internal_and_shared": [1, 2, 1000],
        "receiver_clock_port": clock_port,
        "held_clock_alignment": {
            "compared_sweep_starts": int(held_clock_offsets.size),
            "different_elapsed_visits_above_1e-10": int(
                (held_clock_offsets > 1e-10).sum()
            ),
            "maximum_absolute_elapsed_visit_difference": float(
                held_clock_offsets.max()
            ),
        },
        "receiver_internal_contact": [2, peer],
        "contact_off_changed_receiver_bits_or_probabilities": 0,
        "source_sweep_changed_receiver_bits": 0,
        "held_impulses_with_changed_receiver_bank": int((changed[8:] > 0).sum()),
        "changed_receiver_banks_per_start": changed.tolist(),
        "held_impulses_with_nonzero_conditional_scalar_response": int(
            np.any(abs(exact[8:]) > 1e-10, axis=1).sum()
        ),
        "held_largest_absolute_scalar_probability_difference": float(
            abs(exact[8:]).max()
        ),
        "held_transient": fit_traces(time, readings, design),
        "synthetic_transient": planted,
        "blank": blank,
        "trials": trials,
    }
