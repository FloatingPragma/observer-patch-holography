"""Recover the ordinary calibration and the regional response from saved pointer totals."""

import argparse
from fractions import Fraction as Q
import json
from math import cos, log, pi, sqrt
from pathlib import Path

HERE = Path(__file__).resolve().parent


def mean(values, counts):
    assert len(values) == len(counts) and all(n >= 0 for n in counts)
    return sum(v * n for v, n in zip(values, counts, strict=True)) / sum(counts)


def reference_report(data):
    result = {}
    W = sqrt(log(2 * 200000 / 0.01) / (2 * data["source_shots"]))
    for setting, board in data["panels"].items():
        k = int(setting.split("/")[1])
        all_pairs = board["paired"]
        target = all_pairs["facing_seam"]
        delta = [
            x - y
            for x, y in zip(
                target["source_probabilities"]["reversed"],
                target["source_probabilities"]["dense"],
                strict=True,
            )
        ]
        outside = list(map(Q, target["outside_completion"]))
        for label, pair in all_pairs.items():
            markers = pair["markers"]
            totals = list(map(sum, zip(*markers["paths"].values(), strict=True)))
            assert totals == markers["marked"] and sum(totals) == 4 * markers["passed"]
            assert markers["passed"] + markers["failed"] == markers["attempts"]
            n = board["ports"]
            assert 0 < markers["passed"] <= markers["attempts"] and Q(
                markers["passed"], n * (n - 1) // 2
            ) == Q(pair["gap"])
            energy = list(map(Q, pair["conditional_energy"]))
            for s, ref in pair["reference"].items():
                strength = Q(s)
                p0 = [Q(v, sum(markers["uniform"])) for v in markers["uniform"]]
                p = [
                    (1 - strength) * a + strength * Q(v, sum(totals))
                    for a, v in zip(p0, totals, strict=True)
                ]
                U = [a / b for a, b in zip(p, p0, strict=True)]
                assert (
                    list(map(Q, ref["proportions"])) == p
                    and list(map(Q, ref["ratios"])) == U
                )
                gain = Q(
                    all_pairs["ordinary_exchange"]["reference"][s][
                        "ordinary_parity_difference"
                    ]
                )
                assert gain == strength / Q(pair["gap"])
                assert all(
                    u == 1 - gain * (h - Q(pair["mean_energy"]))
                    for u, h in zip(U, energy, strict=True)
                )
                assert U[1] - U[2] == (0 if label == "separated" else gain)
                score = [-log(float(x)) for x in p]
                for arm, counts in pair["source_counts"].items():
                    assert sum(counts) == data["source_shots"]
                    if arm in pair["source_probabilities"]:
                        expected = pair["source_probabilities"][arm]
                        assert all(
                            abs(v / data["source_shots"] - z) < W
                            for v, z in zip(counts, expected, strict=True)
                        )
                        measured = mean(score, counts) - mean(
                            score, pair["source_counts"]["dense"]
                        )
                        assert (
                            abs(measured - ref["raw_log_contrast"][arm])
                            <= 2 * W * (max(score) - min(score)) + 1e-12
                        )
                        assert abs(measured - ref["measured_log_contrast"][arm]) < 1e-11
                if label == "facing_seam" and gain:
                    value = sum(
                        d * float((1 - u) / gain - r)
                        for d, u, r in zip(delta, U, outside, strict=True)
                    )
                    assert abs(value - (8 * k + 1) * 51 / 1024) < 2e-12
                    assert abs(value - ref["corrected_binding_energy"]) < 2e-11
                for measured, bound in ref["source_entropy_secants"].values():
                    assert (
                        abs(measured - ref["raw_log_contrast"]["reversed"])
                        <= bound + 1e-12
                    )
        pubs = {}
        for arm, real in target["own_publication_reference"].items():
            p = target["source_probabilities"][arm]
            tangent = -sum(d * log(x) for d, x in zip(delta, p, strict=True))
            assert abs(log(p[1] / p[2]) - real["ordinary_odd_minus_even"]) < 1e-13
            assert abs(tangent - real["held_minus_dense_entropy_tangent"]) < 1e-13
            pubs[arm] = tangent
        result[setting] = dict(
            gap=target["gap"],
            reference_ordinary_gain=all_pairs["ordinary_exchange"]["reference"]["1"][
                "ordinary_parity_difference"
            ],
            native_parity_gain=target["own_publication_reference"]["facing"][
                "ordinary_odd_minus_even"
            ],
            reversed_entropy_tangent_by_strength={
                s: v["raw_log_contrast"]["reversed"]
                for s, v in target["reference"].items()
            },
            original_reference_entropy_tangent=pubs,
            interior_binding_energy=target["reference"]["1"][
                "corrected_binding_energy"
            ],
        )
    return result


def read_region(arm, cut, panel, N, W):
    M, k = cut["outside"], panel["kappa"]
    full, cross = panel["full_contacts"], cut["crossings"]
    values, crossing = [], []
    for code in cut["support"]:
        key, z = divmod(code, 2)
        key, outer = divmod(key, 13)
        b, inner = divmod(key, 13)
        values.append(
            24 * k * b
            + (b * (cut["exterior_degree"] / 2 - (8 * k + 1) * inner) / M if M else 0)
            - (
                (8 * k + 1) * b * (b - 1) * cut["exterior_edges"] / (M * (M - 1))
                if M > 1
                else 0
            )
        )
        crossing.append(2 * k * outer - (2 * k + 0.5) * inner - 4 * k * z)
    counts = arm["loads"]
    rec = arm["recovered"]
    assert (
        sum(rec) == sum(counts) == N
        and 0 <= arm["crossing_odd"] <= N
        and all(0 <= v <= N for v in arm["lapse_dark"])
    )
    recovered = full * mean([0, 4 * k, 4 * k + 1], rec)
    exterior = mean(values, counts)
    boundary = mean(crossing, counts) + cross * arm["crossing_odd"] / (2 * N)
    t = panel["stencil_times"]
    coeff = [4 * k, 4 * k + 1 - 4 * k * (1 + cos(pi / (4 * k))) / 2] if k else [1]
    expected = [pi / (4 * k), pi] if k else [pi]
    assert len(t) == len(expected) and all(
        abs(a - b) < 1e-13 for a, b in zip(t, expected, strict=True)
    )
    lapse = cut["contacts"] * sum(
        c * d / N for c, d in zip(coeff, arm["lapse_dark"], strict=True)
    )
    combined = [c - v for c, v in zip(crossing, values, strict=True)]
    # A bounded score per histogram draw has one Hoeffding radius for its full range.
    # Separate arms and instruments use independent enrolled banks.
    common = (4 * k + 1) * full + cut["contacts"] * sum(map(abs, coeff))
    bounds = [
        W * (common + max(combined) - min(combined) + cross / 2),
        W * (common + max(crossing) - min(crossing) + cross / 2),
        W * (common + max(values) - min(values)),
        W * common,
    ]
    scores = [
        recovered - exterior + boundary - lapse,
        recovered + boundary - lapse,
        recovered - exterior - lapse,
        recovered - lapse,
    ]
    assert abs(scores[0]) <= bounds[0] + 1e-8
    return dict(
        read=lapse,
        predicted=recovered - exterior + boundary,
        completed=recovered,
        outside=exterior,
        boundary=boundary,
        residual=scores,
        allowance=bounds,
        read_error=W * cut["contacts"] * sum(map(abs, coeff)),
    )


def summary(flight, ref):
    N = flight["shots"]
    W = sqrt(
        log(2 * flight["comparison_budget"] / (1 - flight["confidence"])) / (2 * N)
    )
    out = {}
    comparisons = 0
    for key, panel in flight["panels"].items():
        whole = panel["regions"][-1]
        totals = 0
        max_scaled = 0.0
        failures = [0, 0, 0]
        signed = {}

        def reduce(cut):
            nonlocal comparisons, totals, max_scaled
            read = {
                s: read_region(a, cut, panel, N, W) for s, a in cut["readings"].items()
            }
            comparisons += 12 * len(read)
            totals += len(read)
            max_scaled = max(
                max_scaled,
                max(abs(v["residual"][0]) / v["allowance"][0] for v in read.values()),
            )
            return read

        for t, cuts in panel["appointments"].items():
            assert list(cuts) == panel["regions"]
            for cut, counts in cuts.items():
                read = reduce(counts)
                rev, base = read["reversed"], read["dense"]
                for j in range(1, 4):
                    if (
                        abs(rev["residual"][j] - base["residual"][j])
                        > rev["allowance"][j] + base["allowance"][j] + 1e-8
                    ):
                        failures[j - 1] += 1
                if cut == whole or (t == "0" and cut == "seam"):
                    row = {
                        name: rev[name] - base[name]
                        for name in (
                            "read",
                            "predicted",
                            "completed",
                            "outside",
                            "boundary",
                        )
                    }
                    row["read_radius"] = rev["read_error"] + base["read_error"]
                    row["difference_radius"] = (
                        rev["allowance"][0] + base["allowance"][0]
                    )
                    signed[f"{t}/{cut}"] = row
                    if cut == whole:
                        assert (
                            abs(row["read"] - ref[key]["interior_binding_energy"])
                            <= row["read_radius"] + 1e-8
                        )
        coherent = {}
        for name, experiment in panel["coherent"].items():
            assert len(experiment["preparation"]["delivery"]) >= 2
            for cut, counts in experiment["cuts"].items():
                read = reduce(counts)
                if cut == whole:
                    even, odd = read["even"], read["odd"]
                    gap = odd["read"] - even["read"]
                    err = odd["read_error"] + even["read_error"]
                    assert abs(gap - int(name == "seam")) <= err + 1e-8
                    coherent[name] = dict(odd_minus_even=gap, radius=err)
        out[key] = dict(
            region_arm_tests=totals,
            largest_residual_over_allowance=max_scaled,
            omissions_excluded_on_reversed_minus_dense=dict(
                zip(("outside_stock", "crossing_work", "both"), failures, strict=True)
            ),
            selected_source_changes=signed,
            held_coherent_controls=coherent,
        )
    assert comparisons + 2500 <= flight["comparison_budget"]
    return dict(
        shots_per_meter=N,
        joint_confidence=flight["confidence"],
        width=W,
        flight_scalar_comparison_upper=comparisons,
        reference=ref,
        flight=out,
    )


def run(directory=HERE):
    ref = reference_report(json.loads((directory / "reference.json").read_bytes()))
    return summary(json.loads((directory / "flight.json").read_bytes()), ref)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--write", action="store_true")
    a = p.parse_args()
    result = run()
    dest = HERE / "analysis.json"
    if a.write:
        dest.write_text(json.dumps(result, indent=2) + "\n")
    else:
        saved = json.loads(dest.read_bytes())

        def close(x, y):
            if isinstance(x, dict):
                return x.keys() == y.keys() and all(
                    close(v, y[k]) for k, v in x.items()
                )
            if isinstance(x, float):
                return abs(x - y) < 1e-9
            return x == y

        assert close(result, saved)
    for k, v in result["flight"].items():
        print(
            k,
            v["region_arm_tests"],
            v["omissions_excluded_on_reversed_minus_dense"],
            v["held_coherent_controls"],
        )
