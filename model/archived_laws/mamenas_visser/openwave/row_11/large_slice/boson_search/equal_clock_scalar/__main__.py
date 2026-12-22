"""Read a finite rotational scalar on a second marked link at equal native clock visits."""

import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from .. import photon_routes_replay as route
from ..vertex_or_transient.__main__ import verify


HERE = Path(__file__).resolve().parent
VISITS = np.sqrt(np.arange(1, 5) * np.arange(9, 13) / 48)
PRECISION = 1e-12


def load_pair(design):
    census = json.loads(route.CENSUS.read_bytes())
    source = json.loads(route.SOURCE.read_bytes())
    owners = census["enrolled_owners"]
    rows = [owner["row"] for owner in owners]
    selected = [rows.index(row) for row in design["rows"]]
    (active,) = [
        edge for edge in census["enrolled_links"] if edge[:2] == selected and edge[-1]
    ]
    assert list(active[4:6]) == design["ports"]
    for owner in selected:
        slots = []
        for left, right, left_slot, right_slot, p, q, live in census["enrolled_links"]:
            if owner in (left, right):
                slots.append(left_slot if owner == left else right_slot)
                if live:
                    assert left == selected[0] and right == selected[1]
                else:
                    assert_identity(p, q)
        for other, slot, p, q in census["exterior_identity_gateways"]:
            if other == owner:
                slots.append(slot)
                assert_identity(p, q)
        assert sorted(slots) == [0, 1, 2]
    records = route.baseline_words(source, [owners[i] for i in selected])
    addresses = tuple(int(owners[i]["address"]) for i in selected)
    words = np.asarray([owners[i]["sector_word"] for i in selected])
    np.testing.assert_array_equal(
        route.sim.source_words(202, addresses, "native"), words
    )
    assert owners[selected[1]]["internal_clock_port"] == design["receiver_clock_port"]
    return records, addresses, words, active[2:4]


def assert_identity(p, q):
    turns = route.rotation_bank(p, q)
    np.testing.assert_allclose(
        turns, np.broadcast_to(np.eye(3), turns.shape), atol=1e-13, rtol=0
    )


def fit(times, values, eligible, design):
    n = design["training_starts"]
    best = None
    for period in design["periods_in_visits"]:
        for decay in design["decays_in_visits"]:
            phase = 2 * np.pi * times / period
            basis = np.stack([np.cos(phase), np.sin(phase)], axis=-1)
            basis *= np.exp(-times[..., None] / decay)
            training = eligible[:n]
            coeff, _, rank, _ = np.linalg.lstsq(
                basis[:n][training], values[:n, :, 0][training], rcond=None
            )
            assert rank == 2
            predicted = basis @ coeff
            improvement = 2 * predicted[..., None] * values - predicted[..., None] ** 2
            score = improvement[:n, :, 0][training].mean()
            if best is None or score > best[0]:
                best = (
                    score,
                    coeff,
                    period,
                    decay,
                    improvement[n:][eligible[n:]].mean(axis=0),
                )
    score, coeff, period, decay, gains = best
    return {
        "period_visits": period,
        "decay_visits": decay,
        "damped_quadratures": coeff.round(11).tolist(),
        "training_mse_gain": round(float(score), 11),
        "held_mse_gains_odd_even_exact": gains.round(11).tolist(),
        "positive_on_all_held_reads": bool(np.all(gains > 0)),
    }


def read_scalar(banks, delta):
    bits = np.unpackbits(banks[..., None], bitorder="little", axis=-1)
    differences = bits[..., 1, :].astype(float) - bits[..., 0, :]
    return np.stack(
        [-2 / 3 * differences[..., start::2].mean(axis=-1) for start in (0, 1)]
        + [delta],
        axis=-1,
    )


def replicate_held_signs(probabilities, eligible, traces, replication):
    shots = replication["shots_per_arm"]
    selected = probabilities[eligible]
    counts = np.stack(
        [
            np.random.default_rng(seed).binomial(shots, selected)
            for seed in replication["seeds"]
        ]
    )
    readout = -(2 / 3) * (counts[:, :, 1] - counts[:, :, 0]) / shots
    chance_radius = np.sqrt(np.log(2 * counts.size / 0.01) / (2 * shots))
    bound = (4 / 3) * chance_radius
    directions = np.where(abs(readout) > bound, np.sign(readout), 0)
    supported = np.all(directions == directions[:1], axis=0) & (directions[0] != 0)
    records = [
        {
            "source_sweep": traces[i][0]["sweep"] - 1,
            "receiver_sweep": traces[i][j]["sweep"],
            "minus_counts_by_lab_and_arm": counts[:, a].tolist(),
        }
        for a, (i, j) in enumerate(np.argwhere(eligible))
    ]
    return {
        "simultaneous_99_scalar_difference_half_width": round(float(bound), 11),
        "agreed_resolved_appointments": int(supported.sum()),
        "agreed_resolved_source_sweeps": sorted(
            {r["source_sweep"] for r, ok in zip(records, supported, strict=True) if ok}
        ),
        "records": records,
    }


def evaluate(design):
    records, owners, words, slots = load_pair(design)
    sectors = (words[:, None] >> np.arange(12)) & 1
    ports = design["ports"]
    source_port, receiving_port = ports
    assert sectors[0, source_port] == sectors[1, receiving_port] == 1
    clock = design["receiver_clock_port"]
    parked = route.law.LABELLING.index(tuple(design["parked_source_seam"]))
    scalar = route.law.LABELLING.index(tuple(design["receiving_scalar_seam"]))
    assert source_port in route.law.LABELLING[parked]
    assert receiving_port in route.law.LABELLING[scalar]
    assert clock not in route.law.LABELLING[scalar]
    assert all(sectors[1, p] == 1 for p in route.law.LABELLING[scalar])
    local_turns = np.array([route.rotation_bank(*edge) for edge in route.law.LABELLING])
    link_turns = route.rotation_bank(*ports)
    draw = route.sim.wide_draws(202)
    starts = [sweep - 1 for sweep in design["one_based_source_sweeps"]]
    assert min(np.diff(starts)) > design["following_sweeps"]
    window = design["following_sweeps"]
    rays = np.zeros((4, 2, 12, 3))  # ordinary, parked, blocked ordinary, blocked parked
    rays[..., 0] = 1
    tick_counts = np.zeros((2, 4), dtype=int)
    trial_index = -1
    age = -1
    trace = []
    for date in range(1000):
        if date in starts:
            rays[1:] = rays[0]
            trial_index += 1
            age = 0
            trace.append([])
        if age > window:
            age = -1
        masks = np.empty((2, 30), dtype=np.uint8)
        order = range(30) if date % 2 == 0 else reversed(range(30))
        for j in order:
            p, q = route.law.LABELLING[j]
            overlap = np.sum(rays[:, :, p] * rays[:, :, q], axis=-1) * (
                sectors[:, p] == sectors[:, q]
            )
            probabilities = np.clip((1 - overlap**2) / 2, 0, 1)
            bits = (
                draw(date, route.sim.INTERNAL, j, owners, 8) < probabilities[..., None]
            )
            bank = np.packbits(bits, axis=-1, bitorder="little")[..., 0]
            masks[:, j] = bank[0]
            counts = bits.sum(axis=-1)
            if 0 < age <= window:
                if j == scalar:
                    np.testing.assert_array_equal(bank[2, 1], bank[3, 1])
                    np.testing.assert_array_equal(
                        probabilities[2, 1], probabilities[3, 1]
                    )
                    trace[trial_index].append(
                        {
                            "sweep": date + 1,
                            "clock_counts": tick_counts.tolist(),
                            "minus_banks": bank[:2, 1].tolist(),
                            "minus_probabilities": probabilities[:2, 1]
                            .round(13)
                            .tolist(),
                        }
                    )
                if clock in (p, q):
                    clipped = np.minimum(4, counts[:2, 1])
                    tick_counts += clipped[:, None] == np.arange(1, 5)
            for port in (p, q):
                prior = rays[:, :, port].copy()
                rays[:, :, port] = (
                    local_turns[j, counts, sectors[:, port]] @ prior[..., None]
                )[..., 0]
                if j == parked and age == 0 and port == source_port:
                    rays[[1, 3], 0, source_port] = prior[[1, 3], 0]
        overlap = np.sum(rays[:, 0, source_port] * rays[:, 1, receiving_port], axis=-1)
        probability = np.clip((1 - overlap**2) / 2, 0, 1)
        external = (
            draw(date, route.sim.EXTERNAL, slots[0], owners[:1], 8)[0]
            < probability[:, None]
        )
        turns = link_turns[external.sum(axis=-1), 1]
        rays[:, 0, source_port] = (turns @ rays[:, 0, source_port, :, None])[..., 0]
        rays[:2, 1, receiving_port] = (
            turns[:2] @ rays[:2, 1, receiving_port, :, None]
        )[..., 0]
        if age == 0:
            tick_counts.fill(0)
        if age >= 0:
            age += 1
        if date + 1 in records:
            posted, terminal_words = records[date + 1]
            np.testing.assert_array_equal(masks, posted[:, :30])
            shared = int(np.packbits(external[0], bitorder="little")[0])
            np.testing.assert_array_equal(
                posted[np.arange(2), np.asarray(slots) + 30], [shared, shared]
            )
            terminal_draws = draw(date, route.sim.READER, 0, owners, 24).reshape(
                2, 2, 12
            )
            terminal_bits = terminal_draws < (1 - rays[0, :, :, 0] ** 2)[:, None, :]
            np.testing.assert_array_equal(
                terminal_bits @ (1 << np.arange(12)), terminal_words
            )
    assert len(trace) == len(starts) and all(len(item) == window for item in trace)
    clocks = np.array([[r["clock_counts"] for r in trial] for trial in trace])
    banks = np.array(
        [[r["minus_banks"] for r in trial] for trial in trace], dtype=np.uint8
    )
    p = np.array([[r["minus_probabilities"] for r in trial] for trial in trace])
    clock_times = clocks @ VISITS
    equal = np.all(clocks[..., 0, :] == clocks[..., 1, :], axis=-1)
    time = clock_times[..., 0]
    n = design["training_starts"]
    delta = -2 / 3 * (p[..., 1] - p[..., 0])
    observations = read_scalar(banks, delta)
    fresh = np.random.default_rng(79614477961450).random((*time.shape, 8))
    signal = 0.20 * np.exp(-time / 32) * np.cos(2 * np.pi * time / 12)
    control = np.packbits(
        np.stack([fresh < 0.25, fresh < (0.25 + signal)[..., None]], axis=2),
        axis=-1,
        bitorder="little",
    )[..., 0]
    plant_fit = fit(time, read_scalar(control, -2 / 3 * signal), equal, design)
    blank_fit = fit(time, np.zeros_like(observations), equal, design)
    assert plant_fit["positive_on_all_held_reads"] and plant_fit["period_visits"] == 12
    assert not blank_fit["positive_on_all_held_reads"]
    held_match = equal[n:]
    changed = banks[..., 0] != banks[..., 1]
    return {
        "archive": json.loads(route.SOURCE.read_bytes())["s3_uri"],
        "source_receipt_sha256": sha256(route.SOURCE.read_bytes()).hexdigest(),
        "geometry_receipt_sha256": sha256(route.CENSUS.read_bytes()).hexdigest(),
        "archive_dates_checked": sorted(records),
        "original_distinct_sign_bits_checked": len(records) * (2 * 30 + 1) * 8,
        "original_terminal_bits_checked": len(records) * 2 * 24,
        "equal_clock_receiving_bookings_per_start": equal.sum(axis=1).tolist(),
        "equal_clock_held_receiving_bookings": int(held_match.sum()),
        "held_receiving_bookings": int(held_match.size),
        "largest_absolute_held_clock_difference_visits": round(
            float(np.abs(np.diff(clock_times[n:], axis=-1)).max()), 11
        ),
        "held_equal_clock_starts_with_changed_bits": int(
            np.any(changed[n:] & held_match, axis=1).sum()
        ),
        "held_equal_clock_starts_with_changed_scalar_probability": int(
            np.any((abs(delta[n:]) > PRECISION) & held_match, axis=1).sum()
        ),
        "largest_held_equal_clock_scalar_probability_difference": round(
            float(np.max(abs(delta[n:][held_match]))), 11
        ),
        "held_equal_clock_changed_scalar_banks": int((changed[n:] & held_match).sum()),
        "blocked_receiving_bookings_with_changed_scalar_input_or_bits": 0,
        "held_equal_clock_line_test": fit(time, observations, equal, design),
        "held_sign_replication": replicate_held_signs(
            p[n:], held_match, trace[n:], design["receiver_replication"]
        ),
        "planted_control": plant_fit,
        "zero_control": blank_fit,
        "traces": trace,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    design = (HERE / "design.json").read_bytes()
    measured = {
        "design_sha256": sha256(design).hexdigest(),
        **evaluate(json.loads(design)),
    }
    out = HERE / "receipt.json"
    if args.write:
        out.write_text(json.dumps(measured, indent=2, allow_nan=False) + "\n")
    else:
        verify(json.loads(out.read_bytes()), measured)
    report = {
        k: v
        for k, v in measured.items()
        if k not in ("traces", "held_sign_replication")
    }
    report["held_sign_replication"] = {
        k: v for k, v in measured["held_sign_replication"].items() if k != "records"
    }
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
