"""Read a native dimer, two material publications, and the two exterior meters."""

import argparse
from collections import Counter
from fractions import Fraction as Q
import json
import math
from pathlib import Path

import numpy as np
from scipy.linalg import expm

from model.candidate_laws.interval_echo import clock
from model.candidate_laws.interval_echo_partition_repair.published_strings import (
    archive,
)
from model.executable_model import federation
from ... import exterior_reader, reference_comparison as sphere
from . import law


HERE = Path(__file__).resolve().parent
SHOTS = 2**20
ALPHA = 0.01
TESTS = 512
BASE_SEED = 19060100


def halfwidth(shots):
    return math.sqrt(math.log(2 * TESTS / ALPHA) / (2 * shots))


def native_apparatus():
    a, b = clock.law.local_term_parts()
    h = a + clock.KAPPA * b
    left, right = (clock.law.SRC.index(load) for load in [(2, 0), (0, 2)])
    columns = np.eye(clock.law.DIM)[:, [left, right]]
    reduced = np.array([[32.5, -0.5], [-0.5, 32.5]])
    exact = clock.law.exact_checks()["checks"]
    assert exact["h_kappa_J_equals_J_seam_term"] and exact["blank_code_reducing"]
    sharp = clock.law.seam_term(clock.KAPPA)
    np.testing.assert_array_equal(sharp @ columns[:9], columns[:9] @ reduced)
    np.testing.assert_allclose(h @ columns, columns @ reduced, atol=2e-13, rtol=0)
    pulse = expm(-0.5j * np.pi * h)
    x = columns.copy()
    transitions = [np.eye(2)]
    worst = 0.0
    for n in range(1, law.CAP + 1):
        x = pulse @ x
        projected = columns.T @ x
        chances = abs(projected) ** 2
        change = (0.0, 0.5, 1.0, 0.5)[n % 4]
        expected = np.array([[1 - change, change], [change, 1 - change]])
        worst = max(
            worst,
            float(np.max(abs(chances - expected))),
            float(np.linalg.norm(x - columns @ projected)),
        )
        transitions.append(chances)
    assert worst < 2e-12
    # The native nondemolition flag and its inverse distinguish the two
    # sharp endpoint loads against a vacant rail. Linearity gives their
    # ordinary projective instrument on coherent superpositions.
    echo = clock.law.echo()
    pointer = np.arange(clock.law.DIM) % len(clock.law.SRC) == clock.law.SRC.index(
        (1, 1)
    )
    for value in (0, 2):
        v = np.eye(clock.law.DIM)[:, clock.law.SRC.index((value, 0))]
        tagged = echo @ v
        assert (
            np.linalg.norm(tagged[pointer != (value == 2)]) < 1e-12
            and np.linalg.norm(echo @ tagged - v) < 1e-12
        )
    car = federation(1)
    endpoints = car.external[0]
    digits = []
    for p in endpoints:
        local = sorted(v for v in car.neighbours[p] if v // 12 == p // 12)
        digits.append((p, local[0], local[1]))
    hardware = []
    for t, hbit in archive.PAIRS:
        row = []
        for inverted in (False, True):
            reg = clock.Registers(car, BASE_SEED)
            reg.initialize_digits(digits)
            for digit, bit in zip(digits, (t, hbit), strict=True):
                reg.publish_tick(digit, bit, {digit[0] // 12})
                assert reg.read_tick(digit, {digit[0] // 12}) == bit
            if inverted:
                a, b, _ = digits[1]
                reg.swap(a, b, {a // 12})
            loads = tuple(int(reg.loads[p]) for p in endpoints)
            ket = np.eye(clock.law.DIM)[:, clock.law.SRC.index(loads)]
            energy = float(ket[:9] @ sharp @ ket[:9])
            assert abs(ket @ h @ ket - energy) < 2e-13
            if loads[0] == loads[1]:
                np.testing.assert_array_equal(sharp @ ket[:9], 0 * ket[:9])
            else:
                # Both native spectral projectors have weight 1/2.
                np.testing.assert_array_equal(
                    (sharp - 32 * np.eye(9)) @ (sharp - 33 * np.eye(9)) @ ket[:9],
                    0 * ket[:9],
                )
                assert energy == 32.5
            row.append(dict(loads=list(loads), mean_energy=energy))
        hardware.append(row)
    return np.array(transitions), dict(
        pulse_probability_error=worst,
        board_cells=car.cells,
        exact_blank_reduction=True,
        boundary=list(endpoints),
        public_digits=[list(digit) for digit in digits],
        energy_by_word=hardware,
    )


def read_bank(
    pulse, q, seed, shots, blank=False, keep_intermediate=True, independent=False
):
    """Sample native flight between actual projective reads; every record reaches a terminal."""
    rng = np.random.default_rng(seed)
    counts = np.zeros((law.CAP, 4), dtype=np.int64)
    intermediate = np.zeros((law.CAP - 1, 2), dtype=np.int64)
    physical_reads = 0
    phases = np.arange(1, law.CAP + 1)
    power = (
        pulse if not blank else np.repeat(np.eye(2)[None, :, :], law.CAP + 1, axis=0)
    )
    for start in range(0, shots, 2**16):
        size = min(shots - start, 2**16)
        # A sharp left launch is randomized by a measured native quarter pulse.
        orientation = (rng.random(size) < pulse[1, 1, 0]).astype(np.int8)
        first = 1 - orientation
        if independent:
            # A separate ordinarily resolved dimer supplies the archived first bit.
            first = (rng.random(size) >= pulse[1, 1, 0]).astype(np.int8)
        age = np.zeros(size, dtype=np.int8)
        for n in phases:
            if not len(first):
                break
            age += 1
            terminal = (
                (rng.integers(2, size=len(first)) == 0)
                if n < law.CAP
                else np.ones(len(first), bool)
            )
            monitor = (~terminal) & (rng.random(len(first)) >= float(q))
            measured = terminal | monitor
            observed = (
                rng.random(int(measured.sum()))
                < power[age[measured], 1, orientation[measured]]
            ).astype(np.int8)
            orientation[measured] = observed
            age[measured] = 0
            counts[n - 1] += np.bincount(
                2 * first[terminal] + orientation[terminal], minlength=4
            )
            physical_reads += int(monitor.sum())
            if n < law.CAP and keep_intermediate:
                intermediate[n - 1] += np.bincount(orientation[monitor], minlength=2)
            first, orientation, age = (
                first[~terminal],
                orientation[~terminal],
                age[~terminal],
            )
    assert counts.sum() == shots
    return dict(
        seed=seed,
        shots=shots,
        terminal_by_tick=counts.tolist(),
        physical_reads=physical_reads,
        retained_intermediate=intermediate.tolist(),
    )


def full_count(bank):
    return np.array(bank["terminal_by_tick"], dtype=np.int64).sum(axis=0)


def verify_terminal(bank, q, phase=False):
    counts = np.array(bank["terminal_by_tick"])
    shots = int(counts.sum())
    widths = halfwidth(shots)
    for i, p in enumerate(law.law(q)):
        assert abs(counts[:, i].sum() / shots - float(p)) <= widths
    if phase:
        for n, row in enumerate(counts, 1):
            p = law.phase_word(q, n)
            for i in range(4):
                assert (
                    abs(row[i] / shots - float(law.stop_probability(n) * p[i]))
                    <= widths
                )


def reference_hits(bank, reference, seed):
    rng = np.random.default_rng(seed)
    hits = 0
    for i, n in enumerate(full_count(bank)):
        slots = rng.integers(len(reference), size=n)
        hits += int(np.count_nonzero(reference[slots] == i))
    return dict(seed=seed, matched=hits, total=bank["shots"])


def weigh(counts, hardware, seed):
    rng = np.random.default_rng(seed)
    readings = []
    for mount in (0, 1):
        unequal = sum(
            int(n)
            for n, row in zip(counts, hardware, strict=True)
            if row[mount]["mean_energy"]
        )
        high = int(rng.binomial(unequal, 0.5))
        readings.append([int(sum(counts)) - unequal, unequal - high, high])
    return readings


def read_energy(histogram):
    n0, n32, n33 = histogram
    return Q(32 * n32 + 33 * n33, n0 + n32 + n33)


def raw_geometry(words, reference, blind=False):
    hist = Counter(reference)
    weights = [words[p] / hist[p] for p in reference]
    assert sum(weights) == 1
    ordinary = sum(w * t for w, (t, h) in zip(weights, reference, strict=True))
    coincidence = sum(w * t * h for w, (t, h) in zip(weights, reference, strict=True))
    assert ordinary == words[1, 0] + words[1, 1] and coincidence == words[1, 1]
    return sphere.geometry_tickets(
        ordinary if blind else ordinary + coincidence, ordinary + coincidence
    )


def run():
    pulse, apparatus = native_apparatus()
    reference = list(archive.posted_words())
    codes = np.array([2 * t + h for t, h in reference], dtype=np.int8)
    assert tuple(np.bincount(codes, minlength=4)) == law.REFERENCE
    gain_stock, collar = exterior_reader.source_counts()["ordinary"]
    assert gain_stock > 0 and collar == 0
    calibration = sphere.geometry_tickets(gain_stock, gain_stock)
    gains = [m / gain_stock for m in sphere.mass_lengths(calibration)]
    ur = np.random.default_rng(BASE_SEED + 700)
    ordinary_high = int(ur.binomial(SHOTS, 0.5))
    unit_energy = [0, SHOTS - ordinary_high, ordinary_high]
    unit = read_energy(unit_energy)
    assert abs(float(unit) - 32.5) < halfwidth(SHOTS)
    pulse_calibration = []
    for k in range(1, law.CAP + 1):
        right = int(ur.binomial(2**18, np.clip(pulse[k, 1, 0], 0.0, 1.0)))
        assert abs(right / 2**18 - (0, 0.5, 1, 0.5)[k % 4]) <= halfwidth(2**18)
        pulse_calibration.append([2**18 - right, right])
    panels = {}
    for i, q in enumerate(law.OMISSION):
        start = BASE_SEED + 10 * i
        source = read_bank(pulse, q, start, SHOTS)
        comparison = read_bank(pulse, q, start + 1, SHOTS)
        matter = read_bank(pulse, q, start + 2, SHOTS)
        energy_bank = read_bank(pulse, q, start + 3, SHOTS)
        for bank in (source, comparison, matter, energy_bank):
            verify_terminal(bank, q, phase=bank is source)
        two = reference_hits(comparison, codes, start + 4)
        counts = full_count(source)
        t, h = (
            Q(int(counts[2] + counts[3]), SHOTS),
            Q(int(counts[1] + counts[3]), SHOTS),
        )
        u = Q(two["matched"], SHOTS)
        inferred = sphere.infer_coincidence(t, h, u, reference)
        error = 44 * halfwidth(SHOTS) / 7
        assert abs(inferred - law.law(q)[3]) <= error
        by_time = np.asarray(source["terminal_by_tick"]).sum(axis=1)
        order_lower = [
            (int(by_time[a - 1]) - int(by_time[b - 1])) / SHOTS - 2 * halfwidth(SHOTS)
            for a, b in ((2, 4), (6, 8))
        ]
        assert min(order_lower) > 0
        words = {
            p: Q(int(n), SHOTS)
            for p, n in zip(archive.PAIRS, full_count(matter), strict=True)
        }
        tickets = raw_geometry(words, reference)
        read = sphere.mass_lengths(tickets)
        exact = {p: w for p, w in zip(archive.PAIRS, law.law(q), strict=True)}
        population = raw_geometry(exact, reference)
        blind = raw_geometry(exact, reference, blind=True)
        for m, g in zip(sphere.mass_lengths(population), gains, strict=True):
            assert abs(m - g * (Q(1, 2) + law.law(q)[3])) < sphere.TOLERANCE
        for m, g in zip(read, gains, strict=True):
            assert (
                abs(m - g * (t + inferred))
                < float(g) * (error + 3 * halfwidth(SHOTS)) + sphere.TOLERANCE
            )
        bm = sphere.mass_lengths(blind)
        assert (
            abs(bm[0] - gains[0] / 2) < sphere.TOLERANCE
            and bm[1] == sphere.mass_lengths(population)[1]
        )
        energy = weigh(full_count(energy_bank), apparatus["energy_by_word"], start + 5)
        match = 2 * law.law(q)[3]
        for row, chance in zip(energy, [1 - match, match], strict=True):
            assert abs(float(read_energy(row) - unit * chance)) < (33 + 1) * halfwidth(
                SHOTS
            )
        panels[str(q)] = dict(
            source=source,
            reference_source=comparison,
            reference_comparison=two,
            exterior_source=matter,
            energy_source=energy_bank,
            energy_seed=start + 5,
            energy_counts=energy,
            local_t_h_u_c=list(map(str, [t, h, u, inferred])),
            source_c_halfwidth=error,
            word_probability=list(map(str, law.law(q))),
            connected=str(law.connected(q)),
            stopping_difference_lower=order_lower,
            source_modular_contrast=float(law.connected(q)) * math.log(5 / 16),
            total_multiplier=str(law.source_multiplier(q)),
            population_geometry=population,
            independent_stock_geometry=tickets,
            blind_geometry=blind,
        )
    dense = panels["0"]
    sparse = panels["1"]
    contrast = [
        float(a - b)
        for a, b in zip(
            sphere.mass_lengths(sparse["population_geometry"]),
            sphere.mass_lengths(dense["population_geometry"]),
            strict=True,
        )
    ]
    absolute = [
        float(a - b)
        for a, b in zip(
            sphere.mass_lengths(sparse["independent_stock_geometry"]),
            sphere.mass_lengths(dense["independent_stock_geometry"]),
            strict=True,
        )
    ]
    assert all(abs(v - float(law.connected(Q(1)) / 4)) < 1e-8 for v in contrast)
    assert (
        Q(sparse["local_t_h_u_c"][3]) - Q(dense["local_t_h_u_c"][3])
        > 2 * sparse["source_c_halfwidth"]
    )
    # In the changed Hamiltonian only the inter-pulse exchange is disabled.
    blanks = [
        read_bank(pulse, q, BASE_SEED + 100 + j, 2**16, blank=True)
        for j, q in enumerate((Q(0), Q(1)))
    ]
    for b in blanks:
        assert full_count(b)[0] == full_count(b)[3] == 0
    independent = [
        read_bank(pulse, q, BASE_SEED + 110 + j, 2**18, independent=True)
        for j, q in enumerate((Q(0), Q(1)))
    ]
    for bank in independent:
        assert max(abs(full_count(bank) / bank["shots"] - 0.25)) < halfwidth(
            bank["shots"]
        )
    erased = read_bank(pulse, Q(0), BASE_SEED, SHOTS, keep_intermediate=False)
    assert erased["terminal_by_tick"] == dense["source"]["terminal_by_tick"]
    assert erased["physical_reads"] == dense["source"]["physical_reads"] > 0
    assert np.sum(erased["retained_intermediate"]) == 0
    return dict(
        schema="oph.two-station-observation-coverage.v1",
        apparatus=apparatus,
        shots_per_bank=SHOTS,
        simultaneous_coverage=1 - ALPHA,
        hoeffding_comparisons_budget=TESTS,
        reference_word_counts=list(law.REFERENCE),
        ordinary_stock=str(gain_stock),
        ordinary_calibration=calibration,
        ordinary_gains=list(map(str, gains)),
        unequal_energy_counts=unit_energy,
        energy_calibration_seed=BASE_SEED + 700,
        pulse_calibration_counts=pulse_calibration,
        panels=panels,
        changed_exchange=blanks,
        independent_source=independent,
        passive_deletion=erased,
        sparse_minus_dense_mass_length=dict(
            population=contrast,
            independent_stock=absolute,
            exact=str(law.connected(Q(1)) / 4),
            inward_acceleration_at_radius_two=str(law.connected(Q(1)) / 16),
        ),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    result = run()
    path = HERE / "records.json"
    if args.write:
        path.write_text(json.dumps(result, indent=2) + "\n")
    else:
        saved = json.loads(path.read_text())
        exterior_reader.check_archive(result, saved)
    print(result["sparse_minus_dense_mass_length"])
