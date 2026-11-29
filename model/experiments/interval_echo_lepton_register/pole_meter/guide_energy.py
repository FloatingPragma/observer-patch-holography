"""Read rest and recoil frequencies of one guided charge against two local stores."""

import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from model.candidate_laws.interval_echo.openwave.electron_field.replay import compare
from model.candidate_laws.interval_echo.openwave.row_11_spectrum.conjugate_flight import (
    measure as guide,
    pulses,
)
from .repair_energy import SOURCE, frequency, storage


def read_mode(generator, word, mode, sign, rng):
    n = len(generator)
    sharp = np.eye(n, dtype=complex)[:, 1]
    prepared = pulses.native_word(sharp, word, storage.K, sign)
    winding = np.exp(2j * np.pi * mode * np.arange(n) / n) / np.sqrt(n)
    np.testing.assert_allclose(abs(np.vdot(winding, prepared)), 1, atol=4e-12, rtol=0)
    returned = pulses.native_word(prepared, word, storage.K, sign, inverse=True)
    np.testing.assert_allclose(returned, sharp, atol=4e-12)
    levels, basis = np.linalg.eigh(generator)
    weights = abs(basis.conj().T @ prepared) ** 2
    split, combine = storage.optics(sign)
    clock = np.array(storage.dimer_clock(rng))
    counts = []
    for wait in storage.WAITS:
        # The inverse pulse word sends this amplitude back to the launch port.
        # The stored arm remains isolated throughout the pulse word and wait.
        overlap = weights @ np.exp(-1j * wait * levels)
        exits = abs(combine @ (split * [overlap, 1])) ** 2
        prob = np.maximum(np.round(np.r_[exits, 1 - exits.sum()], 12), 0)
        counts.append(rng.multinomial(storage.SHOTS, prob / prob.sum()).tolist())
    signal = (np.array(counts)[:, 0] - np.array(counts)[:, 1]) / storage.SHOTS
    fit = storage.fit(signal, clock)
    return {
        "timer_swaps": clock.tolist(),
        "bright_dark_other": counts,
        "frequency": fit["frequency_per_clock_gap"],
        "fit_se": fit["frequency_standard_error"],
    }


def local_cost(records):
    readings = [frequency(records[str(sign)], 1, signed=True) for sign in (-1, 1)]
    return sum(value for value, _ in readings), sum(error for _, error in readings)


def observe(board, ring, reader, words, sign, kappa, predicted_rest, seed_base):
    launch, store = reader
    n = len(ring)
    # Cyclic addressing puts the sharp charge at route position one for both
    # observers. Only the ring bonds are active during the waiting interval.
    start = (ring.index(launch) - 1) % n
    route = ring[start:] + ring[:start]
    gen, private, _ = guide.ring_hamiltonian(
        board, route, {"dark_private": route}, kappa, sign
    )
    np.testing.assert_array_equal(private, np.zeros(n))
    shift = np.roll(np.eye(n), 1, axis=0)
    analytic = (2 * kappa + 1) * np.eye(n) - (shift + shift.T) / 2
    np.testing.assert_allclose(gen, analytic, atol=8e-14, rtol=0)
    modes = []
    for mode in range(3):
        predicted = predicted_rest + 1 - np.cos(2 * np.pi * mode / n)
        seed = seed_base + 100 * launch + 10 * (1 + sign) + mode
        tape = read_mode(gen, words[str(mode)], mode, sign, np.random.default_rng(seed))
        tape.update(mode=mode, seed=seed, predicted=float(predicted))
        if mode:
            delta = tape["frequency"] - modes[0]["frequency"]
            p_squared = 4 * np.sin(np.pi * mode / n) ** 2
            mass = p_squared / (2 * delta)
            tape["kinetic_mass_from_recoil"] = float(mass)
            tape["kinetic_mass_fit_se"] = float(
                mass * np.hypot(tape["fit_se"], modes[0]["fit_se"]) / delta
            )
        modes.append(tape)
    return dict(
        launch=launch, owner=launch // 12, storage=store, sign=sign, modes=modes
    )


def changed_cost_control(board, ring, readers, timer, words):
    # Halve only the coefficient during free waits. All source, routing,
    # reference-phase and analyzer pulses use their original calibration.
    kappa = storage.K / 2
    blocked = set(ring) | set(timer) | {b for _, b in readers}
    ports = next(
        (a, b)
        for a in range(board.n)
        for b in sorted(board.neighbours[a])
        if a not in blocked
        and b not in blocked
        and board.degree[a] == 5
        and board.degree[b] == 6
    )
    calibration = {}
    _, contrast = guide.seam_data(kappa)
    filled = guide.LAW.SRC.index((1, 0))
    for sign in (-1, 1):
        occupied = guide.LAW.SRC.index((1 + sign, 0))
        # All ordinary contacts on the two calibration ports are gated off.
        # Only the five-contact port carries a private reference at load zero.
        diagonal = kappa * (contrast[occupied] - contrast[filled])
        stores = np.diag([diagonal, 0.0])
        calibration[str(sign)] = storage.storage_calibration(
            stores, {5: 0, 6: 1}, sign, 0, np.random.default_rng(41200 + sign)
        )
    rest, error = local_cost(calibration)
    row = observe(board, ring, readers[0], words, -1, kappa, rest, 33110)
    return dict(
        calibration_ports=list(ports),
        calibration=calibration,
        predicted_rest=rest,
        calibration_se_envelope=error,
        reader=row,
    )


def run():
    raw = json.loads(SOURCE.read_bytes())
    rest, calibration_error = local_cost(raw["native"][0]["reference_only"])
    board, _, ring, *_ = guide.layout()
    assert board.cells == 20 and guide.meter() == [0, 1, 2]
    words_path = guide.HERE / "pulses.json"
    words = json.loads(words_path.read_bytes())
    # Each observer has a direct addressed contact to a different six-contact
    # port outside the guide. Such a store has no private degree term.
    readers = sorted(
        (a, int(b))
        for a in ring
        for b in board.neighbours[a]
        if b not in ring and board.degree[b] == 6
    )
    assert len({a // 12 for a, _ in readers}) == 2
    used = set(ring) | {b for _, b in readers}
    quiet = used | {p for u in used for p in board.neighbours[u]}
    timer = next((a, b) for a, b in board.seams if a not in quiet and b not in quiet)
    rows = [
        observe(board, ring, reader, words, sign, storage.K, rest, 27110)
        for reader in readers
        for sign in (-1, 1)
    ]
    control = changed_cost_control(board, ring, readers, timer, words)
    return dict(
        shots_per_wait=storage.SHOTS,
        ring=ring,
        timer_seam=list(timer),
        calibration_source_sha256=sha256(SOURCE.read_bytes()).hexdigest(),
        pulse_source_sha256=sha256(words_path.read_bytes()).hexdigest(),
        predicted_rest=rest,
        calibration_se_envelope=calibration_error,
        readers=rows,
        halved_mismatch_during_wait=control,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    result = run()
    path = Path(__file__).with_suffix(".json")
    if parser.parse_args().write:
        path.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
    else:
        compare(result, json.loads(path.read_text()), "guided charge")
    print("Storage calibration predicts", result["predicted_rest"])
    for row in result["readers"]:
        print(row["owner"], row["sign"], [m["frequency"] for m in row["modes"]])
