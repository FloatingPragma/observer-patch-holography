"""Predict the held position of one guided vacancy or excess from its local current."""

import argparse
from hashlib import sha256
import json
from math import asin, factorial, log, pi, sqrt
from pathlib import Path

import numpy as np
from scipy.linalg import expm

from model.experiments.interval_echo_lepton_register.pole_meter import (
    guide_energy as mass,
)

HERE = Path(__file__).resolve().parent
N = 2**26
TIMES = (1.0, 1.5)
POSITIONS = np.arange(-7, 8)
SCORES = np.roll(POSITIONS, -7)
ERROR = sqrt(log(2 * 240 / 0.01) / (2 * N)) + 1e-12


def tail(distance, time):
    first = time**distance / factorial(distance)
    return first / (1 - time / (distance + 1))


def current_forecast(initial, current, clock_interval):
    """The cut is between coordinates +7 and -7, at distances six and seven."""
    tlo, thi = clock_interval
    cut_error = 15 * thi * tail(6, thi) * tail(7, thi)
    jl, jh = current - ERROR, current + ERROR
    moves = [t * j for t in (tlo, thi) for j in (jl, jh)]
    # The initial read is supported on two consecutive sites.
    return [
        initial - ERROR + min(moves) - cut_error,
        initial + ERROR + max(moves) + cut_error,
    ], cut_error


def counts(rng, probability):
    p = np.maximum(probability, 0)
    return rng.multinomial(N, p / p.sum()).tolist()


def sample(source, second_chart, direction, split, h, seed):
    rng = np.random.default_rng(seed)
    if direction == 0:
        states = list(np.eye(2))  # fair mixture of the two *sharp* positions
    else:
        states = [split[:, 0 if direction > 0 else 1]]
    density = sum(np.outer(s, s.conj()) for s in states) / len(states)
    np.testing.assert_allclose(np.diag(density), [0.5, 0.5], atol=2e-14)
    initial = counts(rng, np.diag(density).real)
    analyzed = split @ density @ split.conj().T
    dual = counts(rng, np.diag(analyzed).real)
    current = (dual[1] - dual[0]) / (2 * N)
    input_position = initial[1] / N
    full = np.zeros_like(h, dtype=complex)
    full[:2, :2] = density
    held = []
    for time in TIMES:
        # Its isolated dimer shares the exchange gap; a sharp port moves to
        # its neighbor with this probability, independent of the system bank.
        clock = int(rng.binomial(N, np.sin(time / 2) ** 2))
        measured_time = 2 * asin(sqrt(clock / N))
        times = [2 * asin(sqrt(p)) for p in (clock / N - ERROR, clock / N + ERROR)]
        prediction, cut_error = current_forecast(input_position, current, times)
        evolution = expm(-1j * time * h)
        expected = np.diag(evolution @ full @ evolution.conj().T).real
        actual = counts(rng, expected)
        center = float(np.dot(SCORES, actual) / N)
        observed = [center - 14 * ERROR, center + 14 * ERROR]
        assert max(observed[0], prediction[0]) <= min(observed[1], prediction[1])
        relabel = [source.index(port) for port in second_chart]
        other_counts = counts(rng, expected[relabel])
        other = float(np.dot(SCORES[relabel], other_counts) / N)
        other_band = [other - 14 * ERROR, other + 14 * ERROR]
        assert max(observed[0], other_band[0], prediction[0]) <= min(
            observed[1], other_band[1], prediction[1]
        )
        speeds = []
        for bounds in (observed, other_band):
            displacements = [
                bounds[0] - input_position - ERROR,
                bounds[1] - input_position + ERROR,
            ]
            possible = [x / t for x in displacements for t in times]
            speeds.append([min(possible), max(possible)])
        assert all(
            v[0] - cut_error / times[0] <= direction / 2 <= v[1] + cut_error / times[0]
            for v in speeds
        )
        held.append(
            dict(
                nominal_time=time,
                clock_swaps=clock,
                clock_interval=times,
                position_counts=actual,
                chart_position_prediction=prediction,
                chart_position_observed=observed,
                second_chart_counts=other_counts,
                second_chart_observed=other_band,
                velocity_intervals=speeds,
                mean_velocity=(center - input_position) / measured_time,
                second_chart_velocity=(other - input_position) / measured_time,
                cut_error=cut_error,
            )
        )
    return dict(
        source_ports=source[:2],
        second_chart=second_chart,
        seed=seed,
        initial_positions=initial,
        after_half_exchange=dual,
        measured_current=current,
        held=held,
    )


def run():
    board, _, ring, *_ = mass.guide.layout()
    certificate = Path(mass.__file__).with_name("guide_energy.json")
    guide = json.loads(certificate.read_bytes())
    assert ring == guide["ring"] and mass.guide.meter() == [0, 1, 2]
    launches = sorted({row["launch"] for row in guide["readers"]})
    assert len(launches) == 2 and len(ring) == 15
    # A complete blocked-shutter route and sharp load instrument are shared
    # with the rest meter. Check the independently archived opposite timer seam.
    assert (
        tuple(guide["timer_seam"]) in board.seams
        or tuple(reversed(guide["timer_seam"])) in board.seams
    )
    cases = []
    for launch in launches:
        i = ring.index(launch)
        route = ring[i:] + ring[:i]
        other_launch = next(p for p in launches if p != launch)
        second = [ring[(ring.index(other_launch) - j) % 15] for j in range(15)]
        for sign in (-1, 1):
            m = mass.guide
            local, _ = m.seam_data(mass.storage.K)
            pair = [m.LAW.SRC.index((1 + sign, 1)), m.LAW.SRC.index((1, 1 + sign))]
            block = local[np.ix_(pair, pair)]
            split = expm(-1j * pi / 2 * block)
            for kappa in (8, 4):
                h, private, _ = m.ring_hamiltonian(
                    board, route, {"dark_private": route}, kappa, sign
                )
                T = np.roll(np.eye(15), 1, axis=0)
                np.testing.assert_allclose(
                    h, (2 * kappa + 1) * np.eye(15) - (T + T.T) / 2, atol=1e-13, rtol=0
                )
                np.testing.assert_array_equal(private, np.zeros(15))
                for direction in (-1, 0, 1):
                    row = sample(
                        route, second, direction, split, h, 168130 + len(cases)
                    )
                    cases.append(
                        dict(
                            launch=launch,
                            ordered_chart=route,
                            sign=sign,
                            kappa=kappa,
                            direction=direction,
                            **row,
                        )
                    )
    return dict(
        rest_meter_sha256=sha256(certificate.read_bytes()).hexdigest(),
        design_sha256=sha256((HERE / "PROTOCOL.md").read_bytes()).hexdigest(),
        shots=N,
        statistical_observables=24 * (2 + 3 * len(TIMES)),
        hoeffding_observable_budget=240,
        simultaneous_one_percent_error=ERROR,
        timer=guide["timer_seam"],
        cases=cases,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    path = HERE / "records.json"
    result = run()
    if parser.parse_args().write:
        path.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
    else:
        mass.compare(
            result, json.loads(path.read_bytes()), "defect current and position"
        )
    for direction in (-1, 0, 1):
        speeds = [
            p["mean_velocity"]
            for s in result["cases"]
            if s["direction"] == direction
            for p in s["held"]
        ]
        print(direction, min(speeds), max(speeds))
