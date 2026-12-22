"""Recover signed area and exterior entropy comparisons from the archived counts."""

from itertools import product
import json
import math
from pathlib import Path

import numpy as np
from scipy.special import xlogy

HERE = Path(__file__).resolve().parent
STEP = 1 / 32
RISK = 0.01 / 8192


def read(name):
    return json.loads((HERE / name).read_bytes())


def same(a, b):
    np.testing.assert_allclose(a, b, atol=5e-11, rtol=8e-11)


def total_interval(g, intervals):
    endpoints = np.asarray(intervals) * g[:, None]
    return [endpoints.min(axis=1).sum(), endpoints.max(axis=1).sum()]


def shape_tests(o, t):
    grad = np.array(o["area_gradient_wrt_lengths"])
    n = o["per_bank"]
    for label, arm in o["results"].items():
        freq = np.array(arm["post_activation_slopes"])
        slope = grad @ (2 * freq / o["reference_p"])
        same(slope, arm["geometry"][0]["fixed_volume_area_slope"])
        for name, sensor in arm["sensors"].items():
            boxes = []
            for detector in sensor["counts"]:
                means = []
                for v in detector:
                    counts = np.asarray(v)
                    assert counts.sum() == n and np.all(counts >= 0)
                    if name == "direct":
                        assert counts.shape == (2,)
                        means.append(counts[0] / n)
                    else:
                        assert counts.shape == (2, 3)
                        means.append((counts[:, 2].sum() - counts[:, 0].sum()) / n)
                span = 1 if name == "direct" else 2
                radius = span * math.sqrt(math.log(2 / RISK) / (2 * n))
                lo, blank, hi = means
                limits = [
                    (hi - lo + s * 2 * radius) / (STEP * (blank + u * radius))
                    for s, u in product((-1, 1), repeat=2)
                ]
                boxes.append([min(limits), max(limits)])
            same(boxes, sensor["edge_length_slope_99"])
            same(total_interval(grad, boxes), sensor["area_slope_99"])
        cp = arm["consecutive_occurrence"]
        cpmean = (cp["counts"][1] - cp["counts"][0]) / (2 * STEP * n)
        same(cpmean, np.mean(cp["held_99"]))
        assert cp["held_99"][0] < cp["slope"] < cp["held_99"][1]
        assert np.sum(arm["entropy_bank"]["counts"], axis=(1, 2)).tolist() == [n, n]
        v0 = arm["finite_arm_shapes"][1]["volume"]
        for shape in arm["finite_arm_shapes"]:
            same(
                shape["area"] * (v0 / shape["volume"]) ** (2 / 3),
                shape["area_at_fixed_volume"],
            )
        if label == "blind":
            assert max(abs(freq)) < 1e-12 and arm["entropy_bank"]["slope_99"][0] > 0
    wait_boxes = []
    for contact in t["runs"]:
        duration_intervals = []
        for arm in contact:
            returns, opportunities, ticks = (
                arm[k] for k in ("returns", "opportunities", "ticks")
            )
            assert 0 < returns <= opportunities and 0 <= ticks <= opportunities
            mean = arm["ticks"] / arm["returns"]
            assert arm["mean_ticks_99"][0] < mean < arm["mean_ticks_99"][1]
            radius = math.sqrt(math.log(2 / RISK) / (2 * opportunities))
            pmin = returns / opportunities - radius
            pmax = (returns - 1) / (opportunities - 1) + math.sqrt(
                math.log(2 / RISK) / (2 * (opportunities - 1))
            )
            band = [
                (ticks / opportunities - radius) / pmax,
                (ticks / opportunities + radius) / pmin,
            ]
            same(band, arm["mean_ticks_99"])
            duration_intervals.append(band)
        lo, ref, hi = duration_intervals
        values = [-z * (1 / b - 1 / a) / STEP for a, z, b in product(lo, ref, hi)]
        wait_boxes.append([min(values), max(values)])
    same(total_interval(grad, wait_boxes), t["timed_fixed_volume_area_slope_99"])
    assert (
        t["timed_fixed_volume_area_slope_99"][0]
        > 0
        > o["results"]["designated"]["sensors"]["direct"]["area_slope_99"][1]
    )
    stationary = o["results"]["designated"]["geometry"][0]
    same(t["predicted_fixed_volume_area_slope"], -stationary["fixed_volume_area_slope"])
    for row in t["repeat_checks"]:
        for count, band in zip(row["counts"], row["held_99"], strict=True):
            assert (
                0 <= count <= row["per_arm"]
                and band[0] < count / row["per_arm"] < band[1]
            )


def exterior_test(x):
    # The first two contrasts versus label 2 span each rim at fixed marginals.
    rim = np.array([[1.0, 0.0, -1.0], [0.0, 1.0, -1.0]])
    basis = np.kron(np.eye(3), np.kron(rim, rim)).T
    n = x["calibration"]["trials"]
    sensor = np.array(x["calibration"]["exterior_counts"]) / n
    ordinary_counts = np.array(x["calibration"]["ordinary_word_counts"])
    assert ordinary_counts.shape == (16, 27) and np.all(
        ordinary_counts.sum(axis=0) == n
    )
    training = ordinary_counts / n
    logs = np.log(training.sum(axis=1))[:, None]
    score = (-xlogy(training, training) + training * logs).sum(axis=0)
    measured = sensor @ basis
    decoder = np.linalg.solve(measured.T, score @ basis)
    same(decoder, x["calibration"]["measured_decoder"])
    gain = np.linalg.norm(np.linalg.inv(measured), np.inf)
    same(gain, x["calibration"]["inverse_infinity_norm"])
    cal_error = math.sqrt(math.log(2 / RISK) / (2 * n))
    same(
        gain * np.abs(basis).sum() * cal_error,
        x["calibration"]["ordinary_invertibility_defect"],
    )
    assert x["calibration"]["ordinary_invertibility_defect"] < 1
    low, high = map(float, read("exterior-rank.json")["determinant"])
    assert low < x["numerical_determinant"] < high < 0
    assert (
        x["studies"]["1"]["numerical_rank"] == 3
        and x["studies"]["2"]["numerical_rank"] == 12
    )
    bank = x["probability_bank"]
    reference = np.ones(27) / 27
    for r in x["records"]:
        tangent = np.array(r["tangent"]).reshape(3, 3, 3)
        same(tangent.sum(axis=1), 0)
        same(tangent.sum(axis=2), 0)
        counts = np.array(r["counts"])
        assert counts.shape == (2, 12) and np.all((0 <= counts) & (counts <= bank))
        estimate = (decoder @ (counts[1] - counts[0])) / (bank * 2 * STEP)
        same(estimate, r["implied"])
        width = abs(decoder).sum() * math.sqrt(
            math.log(2 / RISK) / (2 * bank)
        ) / STEP + np.dot(
            x["calibration"]["contrast_error_by_coordinate"],
            abs(tangent[:, :2, :2].ravel()),
        )
        same([estimate - width, estimate + width], r["joint_99_interval"])
        assert abs(r["expected"] - estimate) <= width
        for t, raw, arm in zip(
            (-STEP, STEP), counts, r["finite_arm_inversion"], strict=True
        ):
            source = reference + basis @ np.linalg.solve(
                measured, raw / bank - sensor @ reference
            )
            same(source, arm["reconstructed"])
            dist = abs(source - reference - t * tangent.ravel()).sum() / 2
            same(dist, arm["actual_tv_error"])
            assert dist < arm["upper_tv_error"] < 0.004
            joint = training * source
            conditional = (
                -xlogy(joint, joint).sum()
                + xlogy(joint.sum(axis=1), joint.sum(axis=1)).sum()
            )
            same(conditional, arm["inferred_conditional_entropy"])
            lo, hi = arm["conditional_entropy_99"]
            assert lo < arm["actual_conditional_entropy"] < hi
    print(
        "Recovered three amplitude sensors, waiting-clock signs, the certified 12-coordinate exterior decoder and six held entropy contrasts from counts."
    )


if __name__ == "__main__":
    shape_tests(read("observations.json"), read("timing.json"))
    exterior_test(read("exterior.json"))
