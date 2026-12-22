"""Reconstruct the reported readings from saved integer outcomes and source recipes."""

from fractions import Fraction
from itertools import product
import json
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
STEP = Fraction(1, 32)


def spectrum(family, t):
    quarter = Fraction(1, 4)
    s = quarter
    if family == "same_admixture":
        s += t
        b = 1 - 10 * (Fraction(1, 3) - Fraction(31, 192) / (Fraction(3, 4) - s / 2))
        admixtures = (b, b)
    else:
        admixtures = (quarter + t, quarter - t / 9)
    return np.array(
        [
            float(w * u)
            for w, b in zip((s, 1 - s), admixtures, strict=True)
            for u in (1 - 2 * b / 3, b / 3, b / 3)
        ]
    )


def check_close(x, y):
    np.testing.assert_allclose(x, y, atol=2e-10, rtol=5e-13)


def check_spectral_prices():
    stress = json.loads((HERE / "spectral-stress.json").read_bytes())
    n = stress["trials_per_bank"]
    assert sum(stress["ordinary_label_counts"]) == n
    k = -np.log(np.array(stress["ordinary_label_counts"]) / n)
    m = []
    bounds = []
    for source in stress["sources"]:
        rows = []
        for arm in source["arms"]:
            labels = np.array(arm["label_counts"])
            assert labels.sum() == n
            bands = np.zeros(3)
            for line in arm["energy"]:
                assert sum(line["counts"]) == n
                for value, count in zip(
                    line["eigenvalues"], line["counts"], strict=True
                ):
                    bands[int(abs(value) >= 0.1) + int(abs(value) >= 1.0)] += count / n
            check_close(bands.sum(), 5.0)
            rows.append([bands[2], bands[1], k @ labels / n])
        slope = (np.array(rows[1]) - rows[0]) / float(2 * STEP)
        check_close(slope, source["high_mid_modular_secants"])
        limits = np.array(source["joint_99"])
        assert np.all(limits[:, 0] < slope) and np.all(slope < limits[:, 1])
        bounds.extend(limits)
        m.append(slope)
    check_close(np.linalg.det(m), stress["determinant"])
    # A determinant is affine in each individual entry. All 512 corners
    # suffice to independently certify the sign over the reported box.
    corners = [np.linalg.det(np.array(v).reshape(3, 3)) for v in product(*bounds)]
    lo, hi = stress["determinant_99"]
    assert lo <= min(corners) <= max(corners) <= hi < 0


def main():
    check_spectral_prices()
    bulk = json.loads((HERE / "bulk-pulses.json").read_bytes())
    tags = json.loads((HERE / "held-tags.json").read_bytes())
    pilot = bulk["pilot_trials"]
    ordinary = spectrum("same_admixture", 0)
    check_close(ordinary, bulk["ideal_reference_six"])
    k = -np.log(ordinary)
    khat = -np.log(np.array(bulk["spectral_reference_counts"]) / pilot)
    lines = bulk["archive"]["ordinary_lines"]
    gains = np.empty((12, 6))
    for address, line_panel in enumerate(lines):
        path = bulk["chosen_paths"][address]
        for line in line_panel:
            raw = line["orthogonal_native_histories"]
            assert len(raw) == 2 ** len(path)
            assert sum(raw) == bulk["archive"]["calibration_shots"]
            gain = sum(raw[1::2]) / sum(raw)
            gains[address, line["line"]] = gain
            check_close(gain, line["estimate"])
            assert line["bounds"][0] <= gain <= line["bounds"][1]
            assert abs(line["matched_endpoint_probability"]) < 1e-13
            if len(path) > 1:
                assert line["pinched_terminal"] < 1e-13
    z = np.sum(khat / gains)
    check_close(z, bulk["ordinary_inverse_gain_sum"])
    area, volume = bulk["cross_clock_geometry"]["area_volume"]
    with np.load(HERE / "word-counts.npz", allow_pickle=False) as records:
        assert len(records.files) == 1 + 2 * len(bulk["held_tests"])

        def terminal(name, panel):
            v = records[name]
            assert v.ndim == 1 and np.all(v >= 0)
            assert len(v) == sum(6 * 2 ** len(path) for path in bulk["chosen_paths"])
            assert int(v.sum()) == panel["total"] == bulk["full_joint_trials"]
            count = int(v[1::2].sum())
            assert count == panel["received"]
            return count / int(v.sum())

        blank = terminal("ordinary_reference", bulk["ordinary_reference"])
        eta = z * blank / area
        check_close(eta, bulk["price_on_ordinary_shell"])
        for name, test in bulk["held_tests"].items():
            doubled = name == "opposite_ports_0_and_3"
            family = (
                "opposite_admixtures"
                if name.endswith("opposite_admixtures")
                else "same_admixture"
            )
            rates = []
            for side, offset in (("lo", -STEP), ("hi", STEP)):
                panel = test["arms"][str(offset)]
                rates.append(terminal(f"{name}_{side}", panel))
                check_close(panel["ab_clock_range"], [area, volume])
                p = spectrum(family, offset)
                dkl = (1 + doubled) * (p @ np.log(p / ordinary))
                check_close(dkl, panel["relative_entropy"])
                assert (
                    abs(panel["finite_ceiling_residual"] + dkl)
                    < test["ordinary_error_with_external_frequency_bound"]
                    * float(2 * STEP)
                    + 1e-12
                )
            slope = z * (rates[0] - rates[1]) / float(2 * STEP)
            expected = (
                (1 + doubled)
                * k
                @ (spectrum(family, STEP) - spectrum(family, -STEP))
                / float(2 * STEP)
            )
            check_close(slope, test["measured_modular_secant"])
            check_close(expected, test["expected_modular_secant"])
            check_close(-slope / eta, test["area_secant"])
            low, high = test["count_and_ordinary_calibration_99"]
            assert low < min(expected, slope) <= max(expected, slope) < high
    check_close(bulk["ideal_all_twelve_price"] / bulk["ideal_three_gateway_price"], 4)
    for run in tags["held"]:
        estimate = 0
        for line in run["lines"]:
            gain = gains[run["owner"], line["line"]]
            check_close(gain, line["ordinary_gain"])
            rates = []
            for arm in line["arms"]:
                stages = [int(arm["offered"]), *map(int, arm["passed_stages"])]
                assert stages[-1] == arm["enrolled"] and stages[0] - stages[-1] == int(
                    arm["rejected"]
                )
                assert all(a >= b for a, b in zip(stages, stages[1:]))
                assert len(stages) == len(run["path"])
                assert 0 <= arm["pulses"] <= arm["enrolled"]
                rates.append(arm["pulses"] / arm["enrolled"])
            estimate += (
                khat[line["line"]] * (rates[0] - rates[1]) / (gain * float(2 * STEP))
            )
        check_close(estimate, run["score"])
        assert run["joint_99"][0] < run["expected"] < run["joint_99"][1]
    assert tags["held"][2]["joint_99"][0] < 0 < tags["held"][3]["joint_99"][0]
    for name, x in tags["affine"].items():
        check_close(
            -x["area_secant"] * x["fixed_price"],
            bulk["held_tests"][name]["measured_modular_secant"],
        )
        check_close(x["fixed_price"], bulk["earlier_three_gateway_measured_price"])
    for port in bulk["signed_generator"].values():
        for source in port.values():
            for arm in source.values():
                assert len(arm) == 5
                for e in arm:
                    counts = e["stored_counts"]
                    assert sum(counts) == pilot
                    measured = np.dot(counts, e["eigenvalues"]) / pilot
                    check_close(measured, e["measured_mean"])
                    assert (
                        abs(measured) <= e["mean_99_halfwidth"]
                        and abs(e["exact_mean"]) < 3e-14
                    )
    print(
        "Independently recovered all 51 pulse banks, 72 gains, 4 tagged contrasts, two prices and 240 signed energy readings."
    )


if __name__ == "__main__":
    main()
