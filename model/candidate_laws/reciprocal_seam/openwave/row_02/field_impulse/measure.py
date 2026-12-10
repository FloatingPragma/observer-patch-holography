"""Read an electric force at the tag and predict its released current and displacement."""

import argparse
from fractions import Fraction
from hashlib import sha256
import json
from math import asin, comb, factorial, log, sqrt
from pathlib import Path

import numpy as np
from scipy.linalg import eigh_tridiagonal

from ..charged_recoil_grating import closed_rims as rims
from ..charged_recoil_grating.measure import compare
from ..stationary_recoil_lines.measure import potential


HERE = Path(__file__).resolve().parent
SHOTS = 1 << 26
PANELS = 16
LOG = log(2 * 256 / 0.01)
SEED = 2026121102


class DetectorSampler:
    """Check each calculated categorical law before reproducing its seeded draw."""

    def __init__(self, generator, reference=None, record=None):
        self.generator = generator
        self.reference = reference
        self.record = record
        self.used = 0

    def multinomial(self, trials, probabilities):
        key = f"bank_{self.used}"
        self.used += 1
        probabilities = np.asarray(probabilities, dtype=np.float64)
        if self.reference is not None:
            original = self.reference[key]
            if original.shape != probabilities.shape:
                raise ValueError(f"{key}: detector outcome alphabets differ")
            variation = np.abs(original - probabilities).sum() / 2
            if not variation <= 3e-13:
                raise ValueError(f"{key}: detector probability variation {variation}")
            probabilities = original
        if self.record is not None:
            self.record[key] = probabilities.copy()
        return self.generator.multinomial(trials, probabilities)


def radius(width):
    return width * sqrt(LOG / (2 * SHOTS))


def interval(value, error):
    return [float(value - error), float(value + error)]


def product(a, b):
    possible = [x * y for x in a for y in b]
    return [min(possible), max(possible)]


def quotient(a, b):
    assert min(b) > 0
    return product(a, [1 / b[1], 1 / b[0]])


def overlaps(a, b):
    return max(a[0], b[0]) <= min(a[1], b[1])


def moment_limits(bias, cut_node=False):
    """Bound ||H^k psi|| using exact compactly supported vectors, for either phase."""

    def advance(vector):
        return {
            n: (potential(n) + bias * n) * vector.get(n, 0)
            - (vector.get(n - 1, 0) + vector.get(n + 1, 0)) / Fraction(2)
            for n in range(min(vector) - 1, max(vector) + 2)
        }

    def norm_upper(vector):
        squared = sum(v**2 for v in vector.values())
        upper = Fraction(int(10000 * sqrt(squared)) + 1, 10000)
        assert upper**2 >= squared
        return upper

    center = {0: Fraction(1)}
    sides = {-1: Fraction(1), 1: Fraction(1)}
    norms = [Fraction(1)]
    for _ in range(5):
        center, sides = advance(center), advance(sides)
        if cut_node:
            norms.append(
                Fraction(82, 100) * norm_upper(center)
                + Fraction(41, 100) * norm_upper(sides)
            )
        else:
            norms.append(Fraction(71, 100) * norm_upper(center) + norm_upper(sides) / 2)
    # The current operator has norm at most one.
    return {
        k: float(sum(comb(k, j) * norms[j] * norms[k - j] for j in range(k + 1)))
        for k in (4, 5)
    }


def evolution(n, bias, phase, cut_node=False):
    energy = np.array([float(potential(int(i)) + bias * int(i)) for i in n])
    eigen, vec = eigh_tridiagonal(energy, np.full(len(n) - 1, -0.5))
    source = np.zeros(len(n))
    source[n == 0] = 1 / sqrt(2)
    source[abs(n) == 1] = phase / 2
    if cut_node:
        source[n == 0] = 2 / sqrt(6)
        source[abs(n) == 1] = phase / sqrt(6)
    coeff = vec.T @ source

    def at(t):
        return vec @ (coeff * np.exp(-1j * eigen * t))

    return at


def quadrature_bank(rng, n, u, bias, which):
    """Random alternating matching. Retain signed outcomes by owner and flux sector."""
    left = np.r_[0, u]
    right = np.r_[u, 0]
    edges = np.arange(n[0] - 1, n[-1] + 1)
    baseline = (abs(left) ** 2 + abs(right) ** 2) / 4
    cross = left.conj() * right
    contrast = cross.imag / 2 if which == "current" else cross.real / 2
    probabilities = np.column_stack((baseline + contrast, baseline - contrast)).clip(0)
    assert abs(probabilities.sum() - 1) < 1e-12
    counts = rng.multinomial(
        SHOTS, probabilities.ravel() / probabilities.sum()
    ).reshape(-1, 2)
    delta = bias + edges // 10 + 0.5
    weight = -np.clip(delta, -6, 6) if which == "force" else np.ones_like(delta)
    estimate = float(weight @ (counts[:, 0] - counts[:, 1]) / SHOTS)
    error = radius(12 if which == "force" else 2) + 1e-11
    return {
        "limits": interval(estimate, error),
        "pair_index_plus_minus_counts": [
            [int(edge), int(pos), int(neg)]
            for edge, (pos, neg) in zip(edges, counts)
            if pos or neg
        ],
    }


def position_bank(rng, n, u):
    probs = abs(u) ** 2
    counts = rng.multinomial(SHOTS, probs / probs.sum())
    observed = float(counts @ np.clip(n, -16, 16) / SHOTS)
    return {
        "limits": interval(observed, radius(32) + 1e-11),
        "displacement_counts": [[int(i), int(c)] for i, c in zip(n, counts) if c],
    }


def predicted_integrals(force, clock, derivatives):
    # Composite Simpson on the equally spaced calibrated appointments. The
    # displacement has dimensionless kernel (1 - t/T), and uses a second T.
    weights = np.array(
        [1 if i in (0, PANELS) else 4 if i % 2 else 2 for i in range(PANELS + 1)]
    )
    observations = np.asarray([entry["limits"] for entry in force])
    currents = weights @ observations / (3 * PANELS)
    positions = (
        (weights * (1 - np.arange(PANELS + 1) / PANELS)) @ observations / (3 * PANELS)
    )
    T = clock[1]
    jerr = T**5 * derivatives[5] / (180 * PANELS**4)
    xerr = T**5 * (T * derivatives[5] + 4 * derivatives[4]) / (180 * PANELS**4)
    current = product(currents, clock)
    position = product(positions, [t**2 for t in clock])
    return {
        "current": [current[0] - jerr, current[1] + jerr],
        "displacement": [position[0] - xerr, position[1] + xerr],
        "quadrature_error_upper": [jerr, xerr],
    }


def two_step_sine(rng, u):
    # Choose one home uniformly, fold its second neighbour onto its first
    # neighbour by a dressed swap, then issue a quadrature comparison.
    # Four of five preparations, on average, lie outside this port pair.
    left, right = np.r_[0, 0, u], np.r_[u, 0, 0]
    sign = (left.conj() * right).imag
    probabilities = (
        np.column_stack(
            (
                abs(left) ** 2 + abs(right) ** 2 + 2 * sign,
                abs(left) ** 2 + abs(right) ** 2 - 2 * sign,
            )
        )
        / 20
    )
    total = probabilities.sum(axis=0)
    counts = rng.multinomial(SHOTS, [total[0], total[1], 1.0 - sum(total)])
    value = 5 * (counts[0] - counts[1]) / SHOTS
    return {"plus_minus_else": counts.tolist(), "limits": interval(value, radius(10))}


def field_work_meter(rng, ledger, bias, clock):
    # A quarter swap onto either neighbour, electric dwell T/2, then odd
    # exchange. The time calibration is supplied by the separate dimer.
    banks = []
    for step in (1, -1):
        work = ledger[10 * bias + step] - ledger[10 * bias]
        probability = (1 - np.sin(float(work) / 2)) / 2
        hits = int(rng.binomial(SHOTS, probability))
        lo, hi = interval(hits / SHOTS, radius(1))
        angles = [asin(1 - 2 * hi), asin(1 - 2 * lo)]
        bounds = quotient(angles, [t / 2 for t in clock])
        assert bounds[0] <= float(work) <= bounds[1]
        banks.append({"direction": step, "odd_counts": hits, "work": bounds})
    fore, back = [b["work"] for b in banks]
    measured = [(fore[0] - back[1]) / 2, (fore[1] - back[0]) / 2]
    return {"directional_banks": banks, "signed_bias": measured}


def phase_impulse(rng, n, clock, biases):
    records = []
    for side in (1, -1):
        for bias in (0, 1, -1, 2):
            at = evolution(n, bias, side, cut_node=True)
            extended = evolution(np.arange(-45, 46), bias, side, cut_node=True)
            banks = []
            pointer = []
            for t in (1 / 16, 1 / 8):
                u = at(t)
                np.testing.assert_allclose(extended(t)[7:-7], u, atol=2e-12, rtol=0)
                first = quadrature_bank(rng, n, u, bias, "current")
                second = two_step_sine(rng, u)
                a, b = first["limits"], second["limits"]
                pointer.append([2 * a[0] - b[1], 2 * a[1] - b[0]])
                banks.append({"one_step": first, "two_step": second})
            a, b = pointer
            T = [t / 8 for t in clock]
            velocity = quotient([(8 * a[0] - b[1]) / 3, (8 * a[1] - b[0]) / 3], T)
            # ||2 sin(p)-sin(2p)|| <=3. All first derivatives of higher
            # harmonics vanish for this source. The bound is for the finite
            # pointer used at the nonzero appointments.
            error = 3 * T[1] ** 4 * moment_limits(bias, cut_node=True)[5] / 288
            limits = [velocity[0] - error, velocity[1] + error]
            ratio = -1 if side == 1 else 5 / 3
            predicted = product(biases[str(bias)]["signed_bias"], [ratio, ratio])
            prediction = ratio * bias
            assert overlaps(limits, predicted)
            assert limits[0] <= prediction <= limits[1]
            if bias and side == -1:
                assert not limits[0] <= -bias <= limits[1]
            records.append(
                {
                    "outer_phase": side,
                    "signed_uniform_bias": bias,
                    "sine_banks": banks,
                    "signed_principal_angle_rate_at_launch": limits,
                    "predicted_rate_from_work": predicted,
                }
            )
    return records


def run(archive=None, *, reference=None, record=None):
    enrollment = json.loads((rims.HERE / "closed-enrollment.json").read_bytes())
    assert enrollment["manifest_sha256"] == rims.MANIFEST
    if archive:
        assert enrollment == rims.enroll(archive)
    assert [
        q[:2] for q in enrollment["oriented_gates_owner_peer_slots_rank_receipts_flux"]
    ] == [list(pair) for pair in rims.enrolled_edges()]
    ledger, turns = rims.records(-65, 100)
    for bias in (-2, -1, 0, 1, 2):
        for n in range(-40, 40):
            assert ledger[10 * bias + n] - ledger[10 * bias] == potential(n) + bias * n

    rng = np.random.Generator(np.random.PCG64(SEED))
    tick = int(rng.binomial(SHOTS, np.sin(0.5) ** 2))
    rng = DetectorSampler(rng, reference, record)
    clock = [2 * asin(sqrt(x)) for x in interval(tick / SHOTS, radius(1))]
    assert clock[0] < 1 < clock[1] < 1.01
    n = np.arange(-38, 39)
    high_n = np.arange(-45, 46)

    # Full dynamics has finite-range off-diagonal norm <=1. The tail of the
    # interaction-picture exponential bounds instruments at |n|>16, till T.
    def shell_tail(m):
        return 1.01**m / factorial(m) / (1 - 1.01 / (m + 1))

    assert sum((s + 6) * shell_tail(s - 2) ** 2 for s in range(16, 50)) < 1e-13
    assert shell_tail(46) < 1e-45 and shell_tail(36) < 1e-35
    calibration_rng = np.random.Generator(np.random.PCG64(SEED + 1))
    biases = {
        str(b): field_work_meter(calibration_rng, ledger, b, clock)
        for b in (0, 1, -1, 2)
    }
    series = []
    for phase in (1, -1):
        factor = quadrature_bank(rng, n, evolution(n, 0, phase)(0), 0, "coherence")
        for bias in (0, 1, -1, 2):
            at = evolution(n, bias, phase)
            extended = evolution(high_n, bias, phase)
            for t in (1 / 16, 1 / 8, 0.5, 1):
                np.testing.assert_allclose(at(t), extended(t)[7:-7], atol=2e-12, rtol=0)
            derivatives = moment_limits(bias)
            force = [
                quadrature_bank(rng, n, at(i / PANELS), bias, "force")
                for i in range(PANELS + 1)
            ]
            early = [
                quadrature_bank(rng, n, at(t), bias, "current") for t in (1 / 16, 1 / 8)
            ]
            a, b = early[0]["limits"], early[1]["limits"]
            # Real starts and real H make current odd in time. This formula
            # cancels its cubic term, with a bound from the fifth derivative.
            T = [t / 8 for t in clock]
            acceleration = quotient([(8 * a[0] - b[1]) / 3, (8 * a[1] - b[0]) / 3], T)
            eps = T[1] ** 4 * derivatives[5] / 288
            acceleration = [acceleration[0] - eps, acceleration[1] + eps]
            low_b, high_b = biases[str(bias)]["signed_bias"]
            short_forecast = product(factor["limits"], [-high_b, -low_b])
            assert overlaps(short_forecast, acceleration)
            forecast = predicted_integrals(force, clock, derivatives)
            held_j = quadrature_bank(rng, n, at(1), bias, "current")
            held_n = position_bank(rng, n, at(1))
            assert overlaps(forecast["current"], held_j["limits"])
            assert overlaps(forecast["displacement"], held_n["limits"])
            if bias:
                # A constant initial acceleration and undriven ballistic drift
                # give different endpoint records from the integrated force.
                assert not overlaps(product(short_forecast, clock), held_j["limits"])
                assert not overlaps(held_n["limits"], [0, 0])
            series.append(
                {
                    "source_phase": phase,
                    "bias_e_on_every_forward_seam": bias,
                    "initial_coherence": factor,
                    "acceleration_predicted_from_bias": short_forecast,
                    "short_current_banks": early,
                    "acceleration_from_short_currents": acceleration,
                    "current_derivative_limits_order_4_and_5": [
                        derivatives[4],
                        derivatives[5],
                    ],
                    "force_banks_from_0_to_one_dwell": force,
                    "integrated_forecast": forecast,
                    "held_current": held_j,
                    "held_displacement": held_n,
                }
            )
    phase_records = phase_impulse(rng, n, clock, biases)
    if reference is not None and rng.used != len(reference):
        raise ValueError("Detector bank count differs")
    return {
        "release": "20261203-electric-seams-v1",
        "level": 202,
        "manifest_sha256": rims.MANIFEST,
        "enrollment_sha256": sha256(
            (rims.HERE / "closed-enrollment.json").read_bytes()
        ).hexdigest(),
        "source_owners": rims.LOAD[0][:1] + rims.LOAD[1][:1],
        "charged_ring": rims.TARGET,
        "neutral_clock_gate": rims.REFERENCE[1:3],
        "one_turn_electric_change_in_thirds": turns["clockwise_round_trip"],
        "calibration_clicks": tick,
        "common_dwell_limits": clock,
        "shots_per_terminal_bank": SHOTS,
        "seed": SEED,
        "panels": series,
        "signed_bias_work_meters": biases,
        "principal_angle_probe": phase_records,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    saved = HERE / "readings.json"
    probabilities = HERE / "detector-probabilities.npz"
    if args.write:
        record = {}
        out = run(args.archive, record=record)
        np.savez_compressed(probabilities, **record)
        saved.write_text(json.dumps(out, indent=2, allow_nan=False) + "\n")
    else:
        with np.load(probabilities, allow_pickle=False) as banks:
            out = run(args.archive, reference=banks)
        compare(out, json.loads(saved.read_bytes()))
    for p in out["panels"]:
        print(
            p["source_phase"],
            p["bias_e_on_every_forward_seam"],
            p["acceleration_from_short_currents"],
            p["integrated_forecast"]["displacement"],
            p["held_displacement"]["limits"],
            p["held_current"]["limits"],
        )
