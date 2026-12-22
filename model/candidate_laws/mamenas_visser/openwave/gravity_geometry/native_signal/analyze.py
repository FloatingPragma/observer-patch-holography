"""Reduce registered terminal, clock, source and distance records with held controls."""

import argparse
import json
import math
import numpy as np
from scipy.stats import beta, binom, t as student
from apparatus import HERE, AGES


def stats(x):
    x = np.asarray(x, dtype=float)
    return dict(
        mean=float(x.mean()),
        variance_of_mean=float(x.var(ddof=1) / len(x)),
        runs=len(x),
    )


def binband(x, n, alpha):
    return [
        0.0 if x == 0 else float(beta.ppf(alpha / 2, x, n + 1 - x)),
        1.0 if x == n else float(beta.ppf(1 - alpha / 2, x + 1, n - x)),
    ]


def fraction(x, alpha):
    n = len(x)
    k = int(np.sum(x))
    return dict(count=k, trials=n, fraction=k / n, interval=binband(k, n, alpha))


def medianband(values, alpha):
    a = np.sort(values)
    k = int(binom.ppf(alpha / 2, len(a), 0.5))
    return [int(a[max(k - 1, 0)]), int(a[min(len(a) - k, len(a) - 1)])]


def compare_rate(obs, pred, critical):
    # Fieller inversion for two independent estimated means. The standard
    # error of the predictor includes all independently acquired short segments.
    u, v = obs["mean"], pred["mean"]
    s, r = obs["variance_of_mean"], pred["variance_of_mean"]
    den = v * v - critical * critical * r
    rad = critical * math.sqrt(v * v * s + u * u * r - critical * critical * s * r)
    assert den > 0
    return dict(
        ratio=u / v, mean_ratio_interval=[(u * v - rad) / den, (u * v + rad) / den]
    )


def load(name):
    return json.loads((HERE / name).read_text())


def cap_panel(data, room, keys):
    c = len(room["cell_ids"])
    dst = room["receiver"]
    src = room["source"]
    out = {}
    conditional = []
    mixed = []
    bound = 0.01 / 6
    for j, key in enumerate(keys):
        raw = data[key]
        r = raw[:, 2:].reshape(-1, 8, c)
        pulse = r[:, 0, dst] <= 256
        F = fraction(pulse, bound)
        out[key] = dict(
            receiver=F,
            local=fraction(r[:, 0, src] <= 256, bound),
            first_polarimeter=fraction(r[:, 4, dst] <= 256, bound),
            second_polarimeter=fraction(r[:, 5, dst] <= 256, bound),
            source_lines=np.bincount(raw[:, 0], minlength=4).tolist(),
            first_minus_by_line=np.bincount(raw[:, 0], weights=raw[:, 1], minlength=4)
            .astype(int)
            .tolist(),
        )
        (conditional if j < 4 else mixed).append(F)
    signs = np.array([1, -1, -1, 1])
    delta = float(np.dot(signs, [v["fraction"] for v in conditional]) / 12)
    ci = sum(
        (
            np.array(v["interval"] if k > 0 else v["interval"][::-1]) * k / 12
            for k, v in zip(signs, conditional)
        ),
        start=np.zeros(2),
    )
    measured = mixed[1]["fraction"] - mixed[0]["fraction"]
    contrast = np.array(mixed[1]["interval"]) - np.array(mixed[0]["interval"][::-1])
    return dict(
        arms=out,
        predicted_12_link_change=delta,
        conditional_prediction_interval=ci.tolist(),
        observed_12_link_change=measured,
        observed_interval=contrast.tolist(),
        exact_collar_change=math.log(2) / 12,
        ordinary_mean_energy_change=0,
    )


def reduce():
    setups = load("local_calibrations.json")
    first = load("long_acquisition.json")
    parts = setups["rooms"]
    recipes = setups["patches"]
    N = len(parts) * len(AGES)
    output = {}
    calibration = {}
    checks = []
    source_order = []
    independent_clocks = np.random.default_rng(62001673)
    cr = student.ppf(1 - 0.01 / (2 * N), 255)
    with (
        np.load(HERE / "long_records.npz") as original,
        np.load(HERE / "local_calibrations.npz") as new,
    ):
        r = parts[0]
        source = r["source"]
        length = np.array(r["geometry"])[source]
        x = original["c0_primary_0"][:, 2:].reshape(-1, 8, len(length))[:, 0]
        y = np.array([x[:, length == n].mean() for n in range(3, 9)])
        slope, offset = np.polyfit(y, np.arange(3, 9), 1)
        for i, r in enumerate(parts):
            src, dst = r["source"], r["receiver"]
            c = len(r["cell_ids"])
            target = r["geometry"][src][dst]
            assert target == r["live_length"][src][dst] == 12
            source_order.append([r["cell_ids"][src], r["cell_ids"][dst]])
            for age in AGES:
                raw = (original if i < 3 else new)[f"c{i}_primary_{age}"][
                    :, 2:
                ].reshape(-1, 8, c)
                tau = raw[:, 0, dst]
                obs = stats(tau)
                mu = se = 0.0
                stored = []
                for p in recipes[i * target : (i + 1) * target]:
                    a = new[f"p{i}_{p['step']}_{9 * (age % 2)}"].astype(float)
                    samples = (
                        a[:, p["to_index"]]
                        if p["step"] == 1
                        else a[:, p["to_index"]] - a[:, p["from_index"]]
                    )
                    est = stats(samples)
                    mu += est["mean"]
                    se += est["variance_of_mean"]
                    stored.append(est["mean"])
                pred = dict(mean=mu, variance_of_mean=se)
                nominal = compare_rate(obs, pred, cr)
                proper = independent_clocks.binomial(8 * tau.astype(int), 0.5) / 4
                src_clock = independent_clocks.binomial(8 * raw[:, 0, src], 0.5) / 4
                independent = stats(proper)
                clock_version = compare_rate(independent, pred, cr)
                key = f"{i}_{age}"
                record = dict(
                    addresses=source_order[-1],
                    age=age,
                    source_mean_local_clock=stats(src_clock)["mean"],
                    receiver_local_clock=independent,
                    clock_ratio_to_short_forecast=clock_version,
                    source_to_receiver_local_difference=stats(proper - src_clock),
                    native_time=obs,
                    median_time=float(np.median(tau)),
                    exact_median_interval=medianband(tau, 0.01 / N),
                    arrival=fraction(tau <= 256, 0.01 / N),
                    polarimeter_means=[float(raw[:, j, dst].mean()) for j in (4, 5)],
                    time_to_8_and_32_local_marks=[
                        float(raw[:, j, dst].mean()) for j in (6, 7)
                    ],
                    hits_by_each_end_meter=[
                        int((raw[:, j, dst] <= 256).sum()) for j in (4, 5)
                    ],
                    constant_speed_distance=float(slope * obs["mean"] + offset),
                    short_forecast=pred,
                    increments=stored,
                    validation=nominal,
                )
                output[key] = record
                checks.append(nominal)
            calibration[str(i)] = dict(
                source=source_order[-1], material_path_links=target
            )
        cap_old = cap_panel(
            original,
            parts[0],
            [*[f"c0_cap_{i}" for i in range(4)], "c0_mixture_8", "c0_mixture_9"],
        )
        cap_new = (
            cap_panel(new, parts[0], [f"calibrated_cap_{i}" for i in range(4, 10)])
            if setups["selected_spectral_seam"]
            else None
        )
        altered = []
        for i, r in enumerate(parts[:3]):
            c = len(r["cell_ids"])
            dst = r["receiver"]
            for env in ("incumbent", "archived"):
                for age in AGES:
                    arms = [
                        original[f"c{i}_{env}_{age}_{m}"][:, 2:].reshape(-1, 8, c)[
                            :, 2, dst
                        ]
                        for m in (0, 1)
                    ]
                    a, b = map(stats, arms)
                    diff = b["mean"] - a["mean"]
                    hw = student.ppf(1 - 0.01 / (2 * 18), 255) * math.sqrt(
                        a["variance_of_mean"] + b["variance_of_mean"]
                    )
                    altered.append(
                        dict(
                            location=i,
                            env=env,
                            age=age,
                            blank_mean=a["mean"],
                            release_mean=b["mean"],
                            difference=diff,
                            approx_simultaneous_interval=[diff - hw, diff + hw],
                        )
                    )
        controls = {}
        for i, r in enumerate(parts[:3]):
            sm = {}
            for kind in ("blank", "no_repair", "polar", "opposite_host"):
                raw = original[f"c{i}_{kind}"][:, 2:].reshape(-1, 8, len(r["cell_ids"]))
                sm[kind] = fraction(raw[:, 0, r["receiver"]] <= 256, 0.01 / (3 * 4))
            controls[str(i)] = sm
    # Inspect the complete initial 320-cell test, including censored launches.
    small = []
    init = load("acquisition.json")
    with np.load(HERE / "observer_records.npz") as smalls:
        d = smalls["link_distance"]
        for k, j in init["jobs"].items():
            a = smalls[k][:, 2:].reshape(-1, 4, 320)
            shell = d[j["source"]] == 12
            small.append(
                dict(
                    job=k,
                    replicates=j["repeats"],
                    receivers=int(shell.sum()),
                    all_hits=int((a[:, 0, shell] <= 64).sum()),
                    runs_with_any_hit=int(np.any(a[:, 0, shell] <= 64, axis=1).sum()),
                )
            )
    verdict = dict(
        all_long_hits=sum(y["arrival"]["count"] for y in output.values()),
        all_long_trials=sum(y["arrival"]["trials"] for y in output.values()),
        simple_max_error=max(
            abs(y["constant_speed_distance"] / 12 - 1) for y in output.values()
        ),
        max_short_forecast_error=max(abs(y["ratio"] - 1) for y in checks),
        held_five_max_error=max(abs(y["ratio"] - 1) for y in checks[9:]),
        time_ratio_range=[
            min(y["ratio"] for y in checks),
            max(y["ratio"] for y in checks),
        ],
        interval_union=[
            min(y["mean_ratio_interval"][0] for y in checks),
            max(y["mean_ratio_interval"][1] for y in checks),
        ],
        short_forecast_within_ten_percent=sum(
            0.9 <= y["mean_ratio_interval"][0] and y["mean_ratio_interval"][1] <= 1.1
            for y in checks
        ),
        clock_forecast_within_ten_percent=sum(
            0.9 <= y["clock_ratio_to_short_forecast"]["mean_ratio_interval"][0]
            and y["clock_ratio_to_short_forecast"]["mean_ratio_interval"][1] <= 1.1
            for y in output.values()
        ),
        active_background_resolved=sum(
            a["approx_simultaneous_interval"][0] * a["approx_simultaneous_interval"][1]
            > 0
            for a in altered
        ),
    )
    return dict(
        verdict=verdict,
        constant_speed_fit=[float(slope), float(offset)],
        paths=calibration,
        readings=output,
        l6_controls=controls,
        contrasts_on_evolving_material=altered,
        primary_320=small,
        ordinary_seam=cap_old,
        new_seam=setups["selected_spectral_seam"],
        spectrally_matched_source=cap_new,
        finite_room_selection=first["ruler"]["eligible_components"],
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--write", action="store_true")
    val = json.loads(
        json.dumps(reduce(), allow_nan=False, default=lambda v: v.item()),
        parse_float=lambda s: float(f"{float(s):.10g}"),
    )
    p = HERE / "results.json"
    if cli.parse_args().write:
        p.write_text(json.dumps(val, indent=2) + "\n")
    else:
        assert json.loads(p.read_text()) == val
    print(json.dumps(val["verdict"]))
