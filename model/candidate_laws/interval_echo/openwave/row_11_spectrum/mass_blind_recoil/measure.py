"""Compare two interventions on the rested Interval Echo material cores."""

import argparse
import json
from pathlib import Path

import numpy as np
from scipy.stats import beta

from model.candidate_laws.interval_echo import candidate
from model.experiments.interval_echo_gauge.flag_measure.measure import meter

from ..mobile_bound.measure import N, filter_amplitude
from ..mobile_bound.sector import eigenpair, orbits, prepare

HERE = Path(__file__).resolve().parent
SEED = 2026113011
SHOTS = 2**29
POWERS = range(-7, 27)
HELD = (3, 4, 5, 6, 7)
COMPOSITIONS = (1, 3, 5)
STRENGTHS = (candidate.KAPPA, 4)
PHASE_TESTS = len(STRENGTHS) * len(COMPOSITIONS) * (2 + 2 * len(HELD))
PHASE_LOG = np.log(2 * PHASE_TESTS * 2 * len(POWERS) / 0.005)
COUNT_TESTS = PHASE_TESTS + len(HELD) * len(STRENGTHS) * len(COMPOSITIONS)
COUNT_ALPHA = 0.005 / COUNT_TESTS
NUMERICAL_RADIUS = 4e-12
OUTCOMES = (
    "source_refusal",
    "not_vacancy",
    "different_momentum",
    "target_filter_refusal",
    "plus",
    "minus",
)


def components(rng, admitted, hit, momentum, line):
    weights = np.array(
        [
            1 - admitted,
            admitted * (1 - hit),
            admitted * (hit - momentum),
            admitted * (momentum - line),
            admitted * line,
        ]
    )
    if np.min(weights) < -1e-12:
        raise ArithmeticError("Inconsistent receiver probabilities")
    weights = weights.clip(0)
    weights /= weights.sum()
    return weights, rng.multinomial(SHOTS, weights)


def rate_interval(n):
    low = beta.ppf(COUNT_ALPHA / 2, n, SHOTS - n + 1) if n else 0.0
    high = beta.ppf(1 - COUNT_ALPHA / 2, n + 1, SHOTS - n) if n < SHOTS else 1.0
    return [float(low), float(high)]


def clock(rng, offset, weights, phase_log=PHASE_LOG):
    """Sample both independent quadratures and unwrap only certified turns."""
    rows = []
    estimate = 0.0
    radius = 8.0  # The prior native offset interval is [-8, 8].
    resolved = None
    for power in POWERS:
        delay = 2.0**power
        angle = delay * offset
        bank = []
        estimates = []
        errors = []
        for quadrature in (np.cos(angle), np.sin(angle)):
            counts = rng.multinomial(SHOTS, weights)
            tagged = int(counts[-1])
            plus = int(rng.binomial(tagged, (1 + quadrature) / 2))
            bank.append([*map(int, counts[:-1]), plus, tagged - plus])
            if tagged:
                estimates.append(2 * plus / tagged - 1)
                errors.append(np.sqrt(2 * phase_log / tagged))
        rows.append(bank)
        if len(estimates) != 2:
            continue
        signal = complex(*estimates)
        error = np.hypot(*errors)
        if abs(signal) <= error:
            continue
        observed = np.angle(signal)
        angular_radius = np.arcsin(error / abs(signal)) + delay * NUMERICAL_RADIUS
        # The previous frequency interval must select the same nearest turn
        # for every phase in the new angular interval.
        turns = np.rint((delay * estimate - observed) / (2 * np.pi))
        unwrapped = observed + 2 * np.pi * turns
        turn_margin = abs(delay * estimate - unwrapped) + delay * radius + angular_radius
        if turn_margin >= np.pi:
            continue
        estimate = unwrapped / delay
        radius = angular_radius / delay
        resolved = dict(offset=float(estimate), radius=float(radius), last_time=delay)
    return dict(counts_by_time=rows, fit=resolved)


def read(rng, offset, admitted, hit, momentum, line):
    weights, counts = components(rng, admitted, hit, momentum, line)
    return dict(
        law_line_offset=float(offset),
        outcome_probabilities=weights.tolist(),
        acceptance_counts=counts.tolist(),
        line_probability_interval=rate_interval(int(counts[-1])),
        clock=clock(rng, offset, weights),
    )


def without_intervention(rng, admitted):
    weights, counts = components(rng, admitted, 1, 0, 0)
    return dict(
        outcome_probabilities=weights.tolist(),
        acceptance_counts=counts.tolist(),
        line_probability_interval=rate_interval(int(counts[-1])),
    )


def add_recoil(reading, rested, center):
    reading["law_energy"] = center + reading["law_line_offset"]
    if rested is not None:
        reading["law_recoil"] = reading["law_line_offset"] - rested["law_line_offset"]
    fit = reading["clock"]["fit"]
    if fit is None:
        return
    energy = center + fit["offset"]
    energy_radius = fit["radius"]
    reading["energy_interval"] = [
        float(energy - energy_radius),
        float(energy + energy_radius),
    ]
    if rested is not None:
        ref = rested["clock"]["fit"]
        delta = fit["offset"] - ref["offset"]
        radius = energy_radius + ref["radius"]
        reading["recoil"] = float(delta)
        reading["recoil_interval"] = [float(delta - radius), float(delta + radius)]


def overlap(a, b):
    return max(a[0], b[0]) <= min(a[1], b[1])


def compare_shell(case):
    """Compute held predictions solely from the independently decoded counts."""
    ref = case["rest"]["energy_interval"]
    anchor = case["first_step"]["recoil_interval"]
    for row in case["held"]:
        transfer = row["phase_ramp"]
        flag = row["vacancy_flag"]
        frequency = row["momentum_radians_per_port"]
        factor = (1 - np.cos(frequency)) / (1 - np.cos(2 * np.pi / N))
        prediction = [float(factor * end) for end in anchor]
        row["one_cosine_prediction_interval"] = prediction
        row["law_one_cosine_residual"] = float(
            transfer["law_recoil"] - factor * case["first_step"]["law_recoil"]
        )
        row["one_cosine_compatible"] = overlap(prediction, transfer["recoil_interval"])
        row["both_clocks_resolved"] = "recoil_interval" in flag
        if row["both_clocks_resolved"]:
            row["clocks_compatible"] = overlap(
                flag["recoil_interval"], transfer["recoil_interval"]
            )
        lower, upper = transfer["energy_interval"]
        assert ref[0] > 0 and lower > 0
        denominator = 2 * (1 - np.cos(frequency))
        row["shell_speed_squared_interval"] = [
            float((lower**2 - ref[1] ** 2) / denominator),
            float((upper**2 - ref[0] ** 2) / denominator),
        ]


def survey(rng, kappa, defects):
    offset0, v0, _, center = eigenpair(N, defects, kappa, 0)
    assert abs(offset0) <= 8
    accepted = abs(v0[0] * filter_amplitude(offset0, center, defects)) ** 2 / N
    rest = read(rng, offset0, accepted, 1, 1, 1)
    add_recoil(rest, None, center)
    rest_fit = rest["clock"]["fit"]
    assert rest_fit is not None

    words = np.asarray(orbits(N, defects)[0])
    record_tags = np.asarray(meter())[words]
    ports = np.arange(N)
    charge_moment = (record_tags - 1) @ ports
    vacancy = record_tags[:, -ports % N] == 0
    hit = (defects + 1) / (2 * N)

    def appointment(index, held):
        q = 2 * np.pi * index / N
        offset, vm, _, _ = eigenpair(N, defects, kappa, index)
        assert abs(offset) <= 8
        filtr = filter_amplitude(offset, center, defects)
        kick = np.exp(-1j * q * charge_moment) * v0
        ramp = read(rng, offset, accepted, 1, 1, abs(filtr * np.vdot(vm, kick)) ** 2)
        add_recoil(ramp, rest, center)
        assert "recoil_interval" in ramp
        if not held:
            return ramp
        flag_vector = (vacancy @ np.exp(-1j * q * ports) / N) * v0
        tag_prob = np.vdot(flag_vector, flag_vector).real
        flag = read(
            rng, offset, accepted, hit, tag_prob,
            abs(filtr * np.vdot(vm, flag_vector)) ** 2,
        )
        add_recoil(flag, rest, center)
        return dict(
            index=index,
            momentum_radians_per_port=float(q),
            phase_ramp=ramp,
            vacancy_flag=flag,
            no_intervention=without_intervention(rng, accepted),
        )

    case = dict(
        kappa=kappa,
        alternating_defects=defects,
        orbit_dimension=len(words),
        sharp_reference=center,
        rest=rest,
        first_step=appointment(1, False),
        held=[appointment(index, True) for index in HELD],
    )
    compare_shell(case)
    return case


def run():
    rng = np.random.default_rng(SEED)
    cases = [survey(rng, k, d) for k in STRENGTHS for d in COMPOSITIONS]
    shared_shell = []
    for strength in STRENGTHS:
        for i, index in enumerate(HELD):
            bands = [
                r["held"][i]["shell_speed_squared_interval"]
                for r in cases
                if r["kappa"] == strength
            ]
            common = max(lo for lo, _ in bands) <= min(hi for _, hi in bands)
            shared_shell.append(dict(kappa=strength, index=index, compatible=common))
    return dict(
        seed=SEED,
        starts=SHOTS,
        exposure_times=[2.0**power for power in POWERS],
        clock_count_order=OUTCOMES,
        acceptance_count_order=[*OUTCOMES[:-2], "accepted_line"],
        preparations=[prepare(d) for d in COMPOSITIONS],
        cases=cases,
        shared_shell_checks=shared_shell,
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    result = json.dumps(run(), indent=1, allow_nan=False) + "\n"
    if args.output:
        args.output.write_text(result)
    else:
        print(result, end="")


if __name__ == "__main__":
    main()
