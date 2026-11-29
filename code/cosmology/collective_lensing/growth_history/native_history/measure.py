"""Native monitored source histories and material-clock calibration."""

import argparse
from fractions import Fraction as Q
import json
import math
from pathlib import Path

import numpy as np
from scipy.linalg import expm
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import connected_components
from scipy.stats import beta

from model.experiments.interval_echo_shell_flux.product_address.green_response.material_recoil.overlap_source.native_boundary.stock.aperture import (
    record_density as density,
)
from model.experiments.interval_echo_shell_flux.product_address.green_response.material_recoil.overlap_source.native_boundary.stock.aperture import (
    collective_retention as retained,
)

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[4]
GRID = 2**51
LEVELS = (0, 1, 2, 4, 8, 16, 32, 64, 128, 256, 512, 1024, 2048, 4096)
P = Q(1, 16)


def setup():
    _, groups = density.classes()
    words = np.concatenate(groups)
    labels = np.concatenate(
        [np.full(len(group), k, int) for k, group in enumerate(groups)]
    )
    offsets = np.cumsum([0] + [len(group) for group in groups])
    lookup = {tuple(w): i for i, w in enumerate(words)}
    W, V, h8, h0 = density.stock.kernels()
    _, _, _, edges, *_ = density.stock.carrier()
    operators = []
    tickets = []
    for seam, (a, b) in enumerate(edges):
        pair = []
        tables = []
        for native in [W, V]:
            rows = []
            cols = []
            weights = []
            table = []
            for i, word in enumerate(words):
                code = 9 * word[4 + seam] + 3 * word[a] + word[b]
                choices = []
                for end in np.flatnonzero(native[:, code]):
                    out = word.copy()
                    out[4 + seam], load = divmod(int(end), 9)
                    out[a], out[b] = divmod(load, 3)
                    dest = lookup[tuple(out)]
                    value = int(native[end, code])
                    rows.append(dest)
                    cols.append(i)
                    weights.append(value)
                    choices.extend([dest] * value)
                assert len(choices) == 64
                table.append(choices)
            operator = csr_matrix(
                (weights, (rows, cols)), shape=(len(words),) * 2, dtype=np.int64
            )
            assert (operator != operator.T).nnz == 0
            assert np.all(np.asarray(operator.sum(0)) == 64)
            assert np.all(labels[np.asarray(rows)] == labels[np.asarray(cols)])
            pair.append(operator)
            tables.append(np.array(table, dtype=np.int32))
        operators.append(tuple(pair))
        tickets.append(np.array(tables))
    for k in range(5):
        sl = slice(offsets[k], offsets[k + 1])
        graph = sum((w + v)[sl, sl] for w, v in operators)
        assert connected_components(graph, directed=False)[0] == 1
        assert np.all(graph.diagonal() > 0)
    full, original, repaired, old_ops, _ = retained.setup()
    indices = np.array([lookup[tuple(word)] for word in full])
    for (w, v), (total, exchange) in zip(operators, old_ops, strict=True):
        assert ((w + v)[indices, :][:, indices] != total).nnz == 0
        assert (v[indices, :][:, indices] != exchange).nnz == 0
    ordinary = np.full(len(words), Q(0), object)
    source = ordinary.copy()
    ordinary[indices] = original
    source[indices] = repaired
    readings = retained.gates(full)
    relay = np.zeros((len(words), 6), object)
    relay[indices] = readings.reshape(len(full), 6)
    for arm in [ordinary, source]:
        assert sum(arm, Q(0)) == 1
        for _, v in operators:
            denominator = math.lcm(*(a.denominator for a in arm))
            integer = np.array([int(a * denominator) for a in arm], dtype=np.int64)
            assert np.array_equal(v @ integer, 64 * integer)
    flag = (density.stock.MAG[words[:, 6]] == 2).astype(int)
    fuel = (words[:, :4] == 2).sum(1) + (density.stock.MAG[words[:, 4:]] == 2).sum(1)
    assert np.array_equal(fuel, labels)
    return (
        words,
        labels,
        offsets,
        operators,
        tickets,
        ordinary,
        source,
        relay,
        flag,
        (W, V, h8, h0),
    )


def exact_dot(integer, reading, denominator):
    return (
        sum((int(n) * r for n, r in zip(integer, reading, strict=True)), Q(0))
        / denominator
    )


def clock_checks(primitives):
    W, V, h8, _ = primitives
    LAW = density.stock.LAW
    h4 = density.stock.source.formation.emission.four_h(4)
    clock = np.array([1, 3])
    outside = np.array([i for i in range(99) if i not in clock])
    rng = np.random.default_rng(6207311)
    trials = 2**22
    rows = {}
    confidence = 0.001
    for k, H4 in [(8, h8), (4, h4)]:
        H = H4 / 4
        assert np.max(abs(H[np.ix_(outside, clock)])) < 1e-14
        block = H[np.ix_(clock, clock)]
        assert np.allclose(block, [[k + 0.5, -0.5], [-0.5, k + 0.5]])
        probabilities = []
        counts = []
        for slot in range(5):
            probability = abs(expm(-1j * slot * np.pi / 2 * block)[0, 0]) ** 2
            exact = [1.0, 0.5, 0.0, 0.5][slot % 4]
            assert abs(probability - exact) < 1e-12
            probabilities.append(exact)
            counts.append(int(rng.binomial(trials, exact)))
        stay = counts[1]
        ci = [
            float(beta.ppf(confidence / 4, stay, trials - stay + 1)),
            float(beta.ppf(1 - confidence / 4, stay + 1, trials - stay)),
        ]
        phase = [math.acos(2 * ci[1] - 1), math.acos(2 * ci[0] - 1)]
        assert phase[0] <= np.pi / 2 <= phase[1]
        free = expm(-1j * np.pi / 2 * H)
        assert np.max(abs(abs(free) ** 2 - V / 64)) < 1e-12
        rows[str(k)] = dict(
            clock_hamiltonian=block.tolist(),
            eigenenergies=np.linalg.eigvalsh(block).tolist(),
            trials_per_setting=trials,
            return_counts=counts,
            exact_return_probabilities=probabilities,
            phase_per_appointment_interval_rad=phase,
            sweep_phase_interval_rad=[3 * a for a in phase],
            source_half_pulse_probability_max_error=float(
                np.max(abs(abs(free) ** 2 - V / 64))
            ),
        )
    U = LAW.echo()
    coherent = abs((U @ U)[2, 2]) ** 2
    monitored = Q(int((W @ W)[2, 2]), 64**2)
    assert abs(coherent - 1) < 1e-13 and monitored == Q(1, 2)
    return dict(
        scope="Separately read ordinary material phase; echo writes occupy declared controlled slots. This calibrates the finite protocol, not cosmic H0.",
        admitted_single_slot_phase_domain_rad=[0, math.pi],
        settings=rows,
        coherent_two_echo_return=float(coherent),
        monitored_two_echo_return=str(monitored),
        native_appointment_phase_rad=float(np.pi / 2),
        appointments_per_sweep=3,
        measured_cosmic_H0_to_native_frequency_ratio=None,
    )


def stationary_initial(words, labels, offsets, flag):
    weights = [Q(math.comb(4, k)) * P**k * (1 - P) ** (4 - k) for k in range(5)]
    state = np.empty(len(words), object)
    fclass = []
    for k, weight in enumerate(weights):
        sl = slice(offsets[k], offsets[k + 1])
        size = offsets[k + 1] - offsets[k]
        state[sl] = weight / int(size)
        fclass.append(Q(int(flag[sl].sum()), int(size)))
    f = sum((w * q for w, q in zip(weights, fclass, strict=True)), Q(0))
    plateau = (
        sum((w * q * q for w, q in zip(weights, fclass, strict=True)), Q(0)) - f * f
    )
    conserved = np.array(
        [weights[k] * fclass[k] / int(offsets[k + 1] - offsets[k]) for k in labels],
        object,
    )
    return state, weights, fclass, f, plateau, conserved


def histories(data):
    words, labels, offsets, ops, _, original, repaired, relay, flag, _ = data
    stationary, weights, fclass, f, plateau, conserved = stationary_initial(
        words, labels, offsets, flag
    )
    delta = repaired - original
    transient = np.array([round(x * GRID) for x in delta], dtype=np.int64)
    memory = np.array(
        [round(x * GRID) for x in (stationary * flag - conserved)], dtype=np.int64
    )
    states = np.array([original, repaired], float).T
    out = {}
    rows = []
    for k in range(5):
        sl = slice(offsets[k], offsets[k + 1])
        subflag = flag[sl]
        formation = Q(
            sum(
                int((w + v)[sl, sl][subflag == 1, :][:, subflag == 0].sum())
                for w, v in ops[-1:]
            ),
            128 * int(offsets[k + 1] - offsets[k]),
        )
        # Only the third appointment can change the third recorded head.
        rows.append(
            dict(
                fuel=k,
                words=int(offsets[k + 1] - offsets[k]),
                initial_weight=str(weights[k]),
                flag_probability=str(fclass[k]),
                births_per_sweep=str(formation),
                deaths_per_sweep=str(formation),
                mean_on_run_sweeps=None
                if formation == 0
                else str(fclass[k] / formation),
                mean_off_run_sweeps=None
                if formation == 0
                else str((1 - fclass[k]) / formation),
            )
        )
    for sweep in range(max(LEVELS) + 1):
        if sweep in LEVELS:
            error = Q((1 + 3 * sweep) * len(words), 2 * GRID)
            dy = exact_dot(memory, flag, GRID)
            lag = plateau + dy
            changes = [exact_dot(transient, relay[:, j], GRID) for j in range(6)]
            tv = (Q(sum(abs(int(x)) for x in transient), GRID) + error) / 2
            endpoint = states.T @ np.array(relay, float)
            for j, value in enumerate(changes):
                assert (
                    abs((endpoint[1, j] - endpoint[0, j]) - float(value))
                    <= float(error) + 1e-12
                )
            out[str(sweep)] = dict(
                appointments=3 * sweep,
                clock_phase_rad=float(3 * sweep * np.pi / 2),
                scalar_rounding_error_upper=str(error),
                flag_mean=str(f),
                equal_time_flag_variance=str(f * (1 - f)),
                lag_covariance_interval=[str(lag - error), str(lag + error)],
                lag_covariance=float(lag),
                within_fuel_memory_interval=[str(dy - error), str(dy + error)],
                conserved_fuel_plateau=str(plateau),
                source_minus_original_relay_interval=[
                    [str(x - error), str(x + error)] for x in changes
                ],
                source_minus_original_relay=[float(x) for x in changes],
                endpoint_relay_probabilities=endpoint.tolist(),
                source_reference_TV_upper=str(tv),
                original_against_original_null=[0.0] * 6,
            )
        if sweep == max(LEVELS):
            break
        for w, v in ops:
            matrix = w + v
            states = matrix @ states / 128
            transient = (matrix @ transient + 64) // 128
            memory = (matrix @ memory + 64) // 128
    return dict(
        source_classes=rows,
        flag_probability=str(f),
        equal_time_flag_variance=str(f * (1 - f)),
        stationary_lag_limit=str(plateau),
        stationary_lag_fraction_of_zero_lag=float(plateau / (f * (1 - f))),
        watched=out,
        exchange_only=dict(
            source_relay_contrast_constant=out["0"]["source_minus_original_relay"],
            flag_lag_covariance_constant=str(f * (1 - f)),
            proof="Each exchange matrix fixes both initial source distributions and preserves the third-head magnitude exactly.",
        ),
        stationary_population_power_multiplier_equal_time=1,
        temporal_covariance_is_a_separate_observable=True,
    )


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--write", action="store_true")
    args = cli.parse_args()
    data = setup()
    out = dict(
        scope="Native monitored record histories in a separately calibrated controlled appointment clock; no astronomical history is selected.",
        clock=clock_checks(data[-1]),
        histories=histories(data),
    )
    path = HERE / "results.json"
    if args.write:
        path.write_text(json.dumps(out, indent=2, allow_nan=False) + "\n")
    else:
        assert json.loads(path.read_text()) == out
    print(
        "Native history:",
        len(data[0]),
        "words; flag probability",
        out["histories"]["flag_probability"],
        "; fuel plateau",
        out["histories"]["stationary_lag_limit"],
    )


if __name__ == "__main__":
    main()
