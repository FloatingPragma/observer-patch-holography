"""Free native flight of the four published rail words and complete regional calorimetry."""

import argparse
from collections import deque
from hashlib import sha256
import json
import math
from pathlib import Path

import numpy as np
from scipy.sparse.linalg import expm_multiply
from scipy.special import jv

from model.candidate_laws.contrast_memory_spherical_v1.sectors import PairSector
from model.candidate_laws.interval_echo import clock
from model.executable_model import federation
from .. import experiment as source

HERE = Path(__file__).resolve().parent
TIMES = (0, 1, 4, 12)
WORDS = ((0, 0), (0, 1), (1, 0), (1, 1))
SOURCE_SHOTS = 2**38
METER_SHOTS = 2**48
CASES = 8192
SEED = 19071001


def width(shots):
    return math.sqrt(math.log(2 * CASES / 0.01) / (2 * shots))


def source_banks(pulse):
    banks = {}
    rng = np.random.default_rng(SEED)
    initial = np.array([pulse[1, 0, 0], pulse[1, 1, 0]])
    for key in ("dense", "sparse"):
        law = np.zeros(4)
        for n in range(1, 10):
            transition = (
                np.linalg.matrix_power(pulse[1], n) if key == "dense" else pulse[n]
            )
            for j, (t, h) in enumerate(WORDS):
                law[j] += initial[1 - t] * transition[h, 1 - t] / 2 ** min(n, 8)
        d = 0 if key == "dense" else 51 / 1024
        np.testing.assert_allclose(
            law, 0.25 + d * np.array([1, -1, -1, 1]), atol=3e-13, rtol=0
        )
        banks[key] = {
            name: rng.multinomial(SOURCE_SHOTS, law / law.sum()).tolist()
            for name in ("calibration", "held")
        }
    return banks


def launch(car, sector):
    digits = []
    for p in car.external[0]:
        a, b = sorted(v for v in car.neighbours[p] if v // 12 == p // 12)[:2]
        digits.append((p, a, b))
    launches = []
    for t, h in WORDS:
        reg = clock.Registers(car, SEED)
        reg.initialize_digits(digits)
        for word, bit in zip(digits, (t, h), strict=True):
            reg.publish_tick(word, bit, {word[0] // 12})
            assert reg.read_tick(word, {word[0] // 12}) == bit
        a, b = np.flatnonzero(reg.loads)
        assert reg.loads[a] == reg.loads[b] == 2
        launches.append((int(a), int(b)))
    start = np.zeros((sector.P, 4))
    start[[sector.index(a, b) for a, b in launches], np.arange(4)] = 1
    return digits, launches, start


def owner_distances(car):
    links = [set() for _ in range(car.cells)]
    for a, b in car.external:
        links[a // 12].add(b // 12)
        links[b // 12].add(a // 12)
    dist = {p // 12: 0 for p in car.external[0]}
    todo = deque(dist)
    while todo:
        here = todo.popleft()
        for other in links[here]:
            if other not in dist:
                dist[other] = 1 + dist[here]
                todo.append(other)
    assert len(dist) == car.cells
    return np.array([dist[i] for i in range(car.cells)])


def propagate(shifted, initial, kappa, degree, times):
    """Chebyshev propagation, with a uniform absolute truncation bound on each column."""
    low, high = -8 * kappa, 2 * degree
    mid = (high + low) / 2
    radius = (high - low) / 2
    z = radius * max(times)
    order = max(2, int(z))
    while True:
        log_bound = (order + 1) * math.log(z / 2) - math.lgamma(order + 2)
        ratio = z / (2 * (order + 2))
        if ratio < 1 and log_bound + math.log(2 / (1 - ratio)) < math.log(1e-16):
            break
        order += 1
    # |J_k(z)| <= (z/2)^k/k! by its real integral representation.
    coeff = {
        t: (2 - (np.arange(order + 1) == 0))
        * ((-1j) ** (np.arange(order + 1) % 4))
        * jv(np.arange(order + 1), radius * t)
        for t in times
        if t
    }
    previous = initial
    current = (shifted @ initial - mid * initial) / radius
    out = {t: c[0] * initial + c[1] * current for t, c in coeff.items()}
    for k in range(2, order + 1):
        nxt = (2 / radius) * (shifted @ current - mid * current) - previous
        for t, c in coeff.items():
            if abs(c[k]) > 1e-22:
                if k % 2:
                    out[t].imag += c[k].imag * nxt
                else:
                    out[t].real += c[k].real * nxt
        previous, current = current, nxt
    if 0 in times:
        out[0] = initial
    for state in out.values():
        np.testing.assert_allclose(
            state.conj().T @ state, np.eye(4), atol=6e-12, rtol=0
        )
    return out, mid, order


def meters(car, sec, psi, kappa, distance):
    """Spectral probabilities at every blank native contact, grouped into complete shells."""
    e = np.array(car.seams)
    a, b = e.T
    shell = distance[np.arange(car.n) // 12]
    size = len(set(shell))
    scale = 4 * kappa
    edge_peak = scale + 1
    # Each endpoint receives one half of its seam energy.
    edge_total = np.bincount(shell[a], minlength=size) + np.bincount(
        shell[b], minlength=size
    )
    onsite = scale * (6 - car.degree)
    caps = edge_peak * edge_total / 2 + np.bincount(
        shell, weights=onsite, minlength=size
    )
    raw = []
    occupancies = []
    adjacency = []
    for word in psi.T:
        prob = abs(word) ** 2
        occ = np.bincount(sec.aa, prob, minlength=car.n) + np.bincount(
            sec.bb, prob, minlength=car.n
        )
        joint = prob[sec.seam_states]
        unequal = occ[a] + occ[b] - 2 * joint
        amplitudes = np.zeros((car.n, car.n), dtype=word.dtype)
        amplitudes[sec.aa, sec.bb] = amplitudes[sec.bb, sec.aa] = word
        coherence = np.empty(len(e))
        for start in range(0, len(e), 128):
            sl = slice(start, start + 128)
            coherence[sl] = np.einsum(
                "ij,ij->i", amplitudes[a[sl]].conj(), amplitudes[b[sl]]
            ).real
        odd = 0.5 * unequal - coherence
        assert min(odd.min(), (unequal - odd).min()) > -3e-12

        def split(values):
            return (
                np.bincount(shell[a], values, minlength=size)
                + np.bincount(shell[b], values, minlength=size)
            ) / 2

        even = edge_peak * split(unequal - odd) / caps
        anti = edge_peak * split(odd) / caps
        site = np.bincount(shell, onsite * occ, minlength=size) / caps
        values = np.column_stack([1 - even - anti - site, even, anti, site])
        assert values.min() > -3e-12
        clipped = np.maximum(0, values)
        raw.append(clipped / clipped.sum(axis=1)[:, None])
        occupancies.append(np.bincount(shell, weights=occ, minlength=size))
        adjacency.append(float(joint.sum()))
    return caps, np.array(raw), np.array(occupancies), adjacency


def meter_bank(probabilities, rng):
    return [rng.multinomial(METER_SHOTS, p).tolist() for p in probabilities]


def energies(bank, caps, kappa):
    scores = np.array([0, 4 * kappa / (4 * kappa + 1), 1, 1])
    return np.asarray(caps) * (np.asarray(bank) @ scores) / METER_SHOTS


def evaluate(caps, word_probs, occupancies, kappa, source_banks, rng):
    scores = np.array([0, 4 * kappa / (4 * kappa + 1), 1, 1])
    exact = (word_probs @ scores) * caps
    calibration = [meter_bank(p, rng) for p in word_probs]
    measured = np.array([energies(counts, caps, kappa) for counts in calibration])
    assert np.all(abs(exact - measured) <= width(METER_SHOTS) * caps + 1e-9)
    trials = {}
    for mounting, perm in (("facing", [0, 1, 2, 3]), ("reversed", [1, 0, 3, 2])):
        arms = {}
        for arm in ("dense", "sparse"):
            cal, held = [
                np.asarray(source_banks[arm][k])[perm] / SOURCE_SHOTS
                for k in ("calibration", "held")
            ]
            probabilities = np.tensordot(held, word_probs, axes=1)
            counts = meter_bank(probabilities, rng)
            observed = energies(counts, caps, kappa)
            forecast = cal @ measured
            # Both independent source banks are within width of their native laws.
            bound = (
                2 * width(METER_SHOTS) * caps
                + 4 * width(SOURCE_SHOTS) * np.ptp(exact, axis=0)
                + 1e-8
            )
            assert np.all(abs(observed - forecast) <= bound)
            load_prob = held @ occupancies / 2
            # Select one of the two terminal doubles uniformly for the load census.
            loads = rng.multinomial(METER_SHOTS, load_prob / load_prob.sum())
            assert np.all(abs(loads / METER_SHOTS - load_prob) <= width(METER_SHOTS))
            arms[arm] = dict(
                energy_counts=counts,
                load_counts=loads.tolist(),
                forecast=forecast.tolist(),
                energy=observed.tolist(),
                forecast_halfwidth=bound.tolist(),
            )
        trials[mounting] = arms
    signed = exact[0] - exact[1] - exact[2] + exact[3]
    return dict(
        caps=caps.tolist(),
        ordinary=calibration,
        word_energy=exact.tolist(),
        word_load=occupancies.tolist(),
        facing_population_change=(51 / 1024 * signed).tolist(),
        arms=trials,
    )


def panel(level, kappa, times, banks):
    car = federation(level)
    sec = PairSector(car)
    digits, launches, initial = launch(car, sec)
    distance = owner_distances(car)
    h = sec.hamiltonian(4 * kappa)
    states, offset, order = propagate(h, initial, kappa, int(max(car.degree)), times)
    check = None
    if level == 0 and kappa == 8:
        # Independent Krylov action for all four launch words at the latest appointment.
        t = max(times)
        alt = expm_multiply((-1j * t) * h, initial) * np.exp(1j * t * offset)
        check = float(np.linalg.norm(alt - states[t], axis=0).max())
        assert check < 8e-11
    energy = [
        48 * kappa
        + (car.degree[a] + car.degree[b]) / 2
        - (8 * kappa + 1) * int(b in car.neighbours[a])
        for a, b in launches
    ]
    groups = {}
    for t in times:
        caps, words, occ, adj = meters(car, sec, states[t], kappa, distance)
        record = evaluate(
            caps,
            words,
            occ,
            kappa,
            banks,
            np.random.default_rng(SEED + 10000 * level + 100 * kappa + t),
        )
        assert np.max(abs(np.array(record["word_energy"]).sum(axis=1) - energy)) < 2e-9
        record["word_adjacent"] = adj
        groups[str(t)] = record
    frozen = None
    if level == 1 and kappa == 8:
        # Block every exchange during the hold while keeping the same diagonal
        # energies. Restore the ordinary spectral meters at the held appointment.
        parked = np.exp(-12j * h.diagonal())[:, None] * initial
        cap, p_word, p_occ, p_adj = meters(car, sec, parked, kappa, distance)
        frozen = evaluate(
            cap, p_word, p_occ, kappa, banks, np.random.default_rng(SEED + 90112)
        )
        frozen["word_adjacent"] = p_adj
        assert max(abs(x) for x in frozen["facing_population_change"][1:]) < 1e-12
    held = groups[str(max(times))]
    capacity = sum(held["caps"][1:])
    word_total = [sum(values[1:]) for values in held["word_energy"]]
    uncertainty = 2 * width(METER_SHOTS) * capacity + 4 * width(SOURCE_SHOTS) * (
        max(word_total) - min(word_total)
    )
    outside = {}
    for mount, pair in held["arms"].items():

        def change(column):
            return sum(pair["sparse"][column][1:]) - sum(pair["dense"][column][1:])

        population = sum(held["facing_population_change"][1:]) * (
            1 if mount == "facing" else -1
        )
        outside[mount] = dict(
            ordinary_forecast=change("forecast"),
            held=change("energy"),
            population=population,
            simultaneous_population_halfwidth=uncertainty,
        )
        assert abs(change("energy") - population) <= uncertainty
    if level == 1 and kappa == 8:
        assert (
            outside["reversed"]["held"] > uncertainty
            and outside["facing"]["held"] < -uncertainty
        )
    return dict(
        frozen=frozen,
        outside=outside,
        owners=car.cells,
        ports=car.n,
        configurations=sec.P,
        digits=[list(x) for x in digits],
        launches=[list(x) for x in launches],
        degrees=[int(car.degree[p]) for d in digits for p in d[:2]],
        distance=distance.tolist(),
        seams=[list(x) for x in car.seams],
        kappa=kappa,
        chebyshev_order=order,
        krylov_column_error=check,
        exact_word_energies=energy,
        readings=groups,
    )


def run():
    pulse, _ = source.native_apparatus()
    banks = source_banks(pulse)
    checked = {}
    for level, k, times in ((0, 8, TIMES), (1, 8, TIMES), (1, 0, (12,))):
        print(
            f"Propagating all four words on {20 * 4**level} owners at coupling {k}",
            flush=True,
        )
        checked[f"{20 * 4**level}/{k}"] = panel(level, k, times, banks)
    return dict(
        schema=1,
        source_shots=SOURCE_SHOTS,
        meter_shots=METER_SHOTS,
        confidence=0.99,
        comparison_budget=CASES,
        source_banks=banks,
        source_sha256=sha256((HERE.parent / "records.json").read_bytes()).hexdigest(),
        panels=checked,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    data = run()
    dest = HERE / "transport.json"
    if args.write:
        dest.write_text(json.dumps(data, indent=1, default=lambda x: x.item()) + "\n")
    else:
        source.exterior_reader.check_archive(data, json.loads(dest.read_text()))
    print({key: row["exact_word_energies"] for key, row in data["panels"].items()})
