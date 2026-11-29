"""Independent native gate-ticket and material readout banks for the lag law."""

import argparse
from fractions import Fraction as Q
import json
import math

import numpy as np
from scipy.stats import beta

from . import measure as model


def interval(successes, trials, alpha):
    lo = (
        0.0
        if successes == 0
        else float(beta.ppf(alpha / 2, successes, trials - successes + 1))
    )
    hi = (
        1.0
        if successes == trials
        else float(beta.ppf(1 - alpha / 2, successes + 1, trials - successes))
    )
    return [lo, hi]


def initial(rng, probabilities, size):
    return rng.choice(len(probabilities), size, p=np.asarray(probabilities, float))


def step(rng, words, tickets, write_probability=0.5):
    writes = 0
    for table in tickets:
        gate = (rng.random(len(words)) >= write_probability).astype(int)
        writes += int((gate == 0).sum())
        words = table[gate, words, rng.integers(64, size=len(words))]
    return words, writes


def stationary_banks(data):
    words, labels, offsets, _, tickets, _, _, _, flag, _ = data
    pi, weights, fclass, f, plateau, _ = model.stationary_initial(
        words, labels, offsets, flag
    )
    n = 2**22
    rng = np.random.default_rng(1730613)
    start = initial(rng, pi, n)
    first = flag[start]
    fuel = labels[start]
    final, write_count = step(rng, start, tickets)
    last = flag[final]
    assert np.array_equal(labels[final], fuel)
    joint = np.bincount(2 * first + last, minlength=4)
    born = int(joint[1])
    died = int(joint[2])
    history = json.loads((model.HERE / "results.json").read_text())["histories"]
    exact_rate = sum(
        (
            w * Q(row["births_per_sweep"])
            for w, row in zip(weights, history["source_classes"], strict=True)
        ),
        Q(0),
    )
    births = interval(born, n, 0.001)
    deaths = interval(died, n, 0.001)
    assert (
        births[0] <= float(exact_rate) <= births[1]
        and deaths[0] <= float(exact_rate) <= deaths[1]
    )
    classes = []
    flo = []
    fhi = []
    for k in range(5):
        selected = fuel == k
        count = int(selected.sum())
        positive = int(first[selected].sum())
        ci = interval(positive, count, 0.001 / 5)
        assert ci[0] <= float(fclass[k]) <= ci[1]
        flo.append(ci[0])
        fhi.append(ci[1])
        classes.append(
            dict(
                fuel=k,
                trials=count,
                initial_positive_flags=positive,
                initial_flag_interval=ci,
                joint_counts=np.bincount(
                    2 * first[selected] + last[selected], minlength=4
                ).tolist(),
            )
        )
    w = np.array(weights, float)
    plateau_interval = [
        max(0, float(w @ np.array(flo) ** 2 - (w @ fhi) ** 2)),
        float(w @ np.array(fhi) ** 2 - (w @ flo) ** 2),
    ]
    assert plateau_interval[0] <= float(plateau) <= plateau_interval[1]
    no_write, events = step(np.random.default_rng(1730614), start[: 2**19], tickets, 0)
    assert events == 0 and np.array_equal(flag[no_write], first[: 2**19])
    return dict(
        trials=n,
        joint_counts=joint.tolist(),
        native_write_choices=write_count,
        appointment_choices=3 * n,
        birth_probability_interval=births,
        death_probability_interval=deaths,
        exact_births_per_sweep=str(exact_rate),
        fuel_strata=classes,
        plateau_from_independent_fuel_reads_interval=plateau_interval,
        exact_plateau=str(plateau),
        exchange_only_control=dict(
            trials=2**19,
            flags_changed=int((flag[no_write] != first[: 2**19]).sum()),
            write_events=events,
        ),
    )


def lag_bank(data):
    words, labels, offsets, _, tickets, _, _, _, flag, _ = data
    pi, _, _, f, _, _ = model.stationary_initial(words, labels, offsets, flag)
    n = 2**18
    levels = (0, 1, 4, 16, 64, 256)
    rng = np.random.default_rng(1730621)
    states = initial(rng, pi, n)
    first = flag[states]
    fuel = labels[states]
    h = json.loads((model.HERE / "results.json").read_text())["histories"]["watched"]
    half = math.sqrt(math.log(2 * 4 * len(levels) / 0.003) / (2 * n))
    rows = {}
    writes = 0
    for sweep in range(max(levels) + 1):
        if sweep in levels:
            last = flag[states]
            counts = np.bincount(2 * first + last, minlength=4)
            p = counts / n
            lo = np.maximum(p - half, 0)
            hi = np.minimum(p + half, 1)
            cov = [
                float(lo[3] - (hi[2] + hi[3]) * (hi[1] + hi[3])),
                float(hi[3] - (lo[2] + lo[3]) * (lo[1] + lo[3])),
            ]
            target = h[str(sweep)]["lag_covariance"]
            assert cov[0] <= target <= cov[1]
            rows[str(sweep)] = dict(
                joint_counts=counts.tolist(),
                held_covariance_interval=cov,
                predicted_covariance=target,
                flags_positive_at_endpoint=int(last.sum()),
                fuel_record_changes=int((labels[states] != fuel).sum()),
            )
        if sweep < max(levels):
            states, count = step(rng, states, tickets)
            writes += count
    return dict(
        trials=n,
        held_levels=list(levels),
        joint_cell_halfwidth=half,
        native_write_choices=writes,
        appointment_choices=3 * n * max(levels),
        rows=rows,
    )


def relay_bank(data):
    _, _, _, _, tickets, original, repaired, relay, _, _ = data
    exact = json.loads((model.HERE / "results.json").read_text())["histories"][
        "watched"
    ]
    rows = {}
    total_banks = 8
    for lag in [0, 16]:
        counts = {}
        intervals = {}
        n = 2**20
        for arm, probabilities in [("original", original), ("source", repaired)]:
            for probe in [0, 1]:
                rng = np.random.default_rng(
                    1730700 + lag * 20 + (arm == "source") * 3 + probe
                )
                states = initial(rng, probabilities, n)
                for _ in range(lag):
                    states, _ = step(rng, states, tickets)
                readings = np.array(relay[:, 4 + probe], float)[states]
                successes = int((rng.random(n) < readings).sum())
                ci = interval(successes, n, 0.002 / total_banks)
                predicted = exact[str(lag)]["endpoint_relay_probabilities"][
                    int(arm == "source")
                ][4 + probe]
                assert ci[0] <= predicted <= ci[1]
                key = f"{arm}/probe{probe + 1}"
                counts[key] = successes
                intervals[key] = ci
        differences = {}
        for probe in [1, 2]:
            a = intervals[f"original/probe{probe}"]
            b = intervals[f"source/probe{probe}"]
            delta = [b[0] - a[1], b[1] - a[0]]
            target = exact[str(lag)]["source_minus_original_relay"][3 + probe]
            assert delta[0] <= target <= delta[1]
            differences[str(probe)] = dict(
                held_difference_interval=delta, predicted_difference=target
            )
        rows[str(lag)] = dict(
            trials_per_bank=n,
            successes=counts,
            probability_intervals=intervals,
            differences=differences,
        )
    null = {}
    n = 2**18
    for j in range(2):
        rng = np.random.default_rng(1730800 + j)
        states = initial(rng, original, n)
        for _ in range(16):
            states, _ = step(rng, states, tickets)
        success = int((rng.random(n) < np.asarray(relay[:, 4], float)[states]).sum())
        null[str(j)] = dict(successes=success, interval=interval(success, n, 0.001 / 2))
    a = null["0"]["interval"]
    b = null["1"]["interval"]
    assert b[0] - a[1] <= 0 <= b[1] - a[0]
    return dict(
        rows=rows,
        null_original_against_original=dict(
            trials_per_bank=n,
            banks=null,
            difference_interval=[b[0] - a[1], b[1] - a[0]],
        ),
    )


def run():
    data = model.setup()
    return dict(
        scope="Native gate choices and terminal sharp-word readings, with fresh relay endpoint copies and all zero flags retained.",
        error_budget=dict(
            clock_calibration=0.001,
            formation_birth_and_death=0.002,
            fuel_flag_intervals=0.001,
            lag_joint_cells=0.003,
            relay_probabilities=0.002,
            relay_null=0.001,
        ),
        joint_coverage_lower=0.99,
        stationary_births=stationary_banks(data),
        held_lag=lag_bank(data),
        relay_endpoints=relay_bank(data),
    )


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--write", action="store_true")
    args = cli.parse_args()
    out = run()
    path = model.HERE / "records.json"
    if args.write:
        path.write_text(json.dumps(out, indent=2, allow_nan=False) + "\n")
    else:
        assert json.loads(path.read_text()) == out
    print(
        "Native banks passed:",
        out["stationary_births"]["trials"],
        "formation samples;",
        out["held_lag"]["trials"],
        "lag histories; relay sources at 0/16 sweeps, joint coverage >=",
        out["joint_coverage_lower"],
    )


if __name__ == "__main__":
    main()
