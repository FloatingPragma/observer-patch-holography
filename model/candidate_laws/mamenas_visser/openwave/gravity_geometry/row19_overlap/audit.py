"""Recompute the headlines from recorded counts using the Python standard library."""

import json
import math
from pathlib import Path

HERE = Path(__file__).resolve().parent


def read(name):
    return json.loads((HERE / (name + ".json")).read_text())


def near(x, y, tol=2e-10):
    if abs(x - y) > tol:
        raise ValueError((x, y))


def check():
    work = read("work")
    first = work["rows"][0]
    clock = work["references"][0]
    nc, ns = clock["quadrature_hits"]
    n = clock["reads"]
    gamma = 0.5 * math.atan2(2 * ns / n - 1, 2 * nc / n - 1)
    for test in ("overlap", "ordinary"):
        row = first["slopes"][test]
        low, high = row["signed_readings"]
        delta = (high[2] - high[0] - low[2] + low[0]) / (sum(low) / 4)
        near(gamma * delta, row["held"])
    c = first["isolated_ordinary_banks"]
    # A component is the clock reading in each final line, offset by the initial lower line.
    forms = [[(v[1] + 2 * v[2]) / sum(v) for v in k] for k in c["booked_line_counts"]]
    estimates = []
    for a, b in work["fine_pair_order"]:
        w = 0
        for h, (m, q) in enumerate(c["calibration_minus"]):
            p = m[a] / work["calibration_trials"]
            w += (
                math.comb(4, h)
                / 16
                * sum(
                    (p if i else 1 - p)
                    * (
                        forms[i][0]
                        + q[i][b]
                        / work["calibration_trials"]
                        * (forms[i][1] - forms[i][0])
                    )
                    for i in (0, 1)
                )
            )
        estimates.append(w)
    for label, variation in (
        ("overlap", work["overlap_transfer"]),
        ("ordinary", work["ordinary_transfer"]),
    ):
        near(
            gamma * sum(a * b for a, b in zip(estimates, variation)),
            first["slopes"][label]["forecast"],
        )
    pulse = read("all-signs")
    counts = pulse["rows"][0]["source_counts"]
    num = 0.0
    for mark, v in enumerate(counts):
        for value, (a, b) in zip(v, pulse["fine_pair_order"]):
            num += value * math.log(1.5 if a == b or mark else 0.75)
    near(num / pulse["source_trials"], pulse["observed_log_likelihood_gain"])

    def flatten_counts(s):
        if isinstance(s[0], int):
            return s
        parts = [flatten_counts(t) for t in s]
        return [sum(row[i] for row in parts) for i in range(3)]

    observed = [flatten_counts(r["complete_held_energy_counts"]) for r in pulse["rows"]]
    shift = (observed[0][2] - observed[0][0] - observed[1][2] + observed[1][0]) / pulse[
        "work_trials"
    ]
    near(shift * pulse["clock"]["angle"], pulse["spectral_work_live_minus_sham"])
    bounds = read("intervals")
    for metric, candidate in [
        (bounds["overlap"], first["slopes"]["overlap"]["forecast_99"]),
        (bounds["ordinary"], first["slopes"]["ordinary"]["forecast_99"]),
        (bounds["all_signs_live_minus_sham"], pulse["spectral_work_99"]),
    ]:
        assert candidate[0] < metric[0] < metric[1] < candidate[1]
    rec = read("recovery")
    near(rec["analytic"][0]["minimax_TV"], 1 / 18)
    for line, parity, coarse in zip(
        rec["native_spectrometer"]["conditional"],
        rec["native_spectrometer"]["held_pair_orientation"],
        rec["native_spectrometer"]["held_coarse_cells"],
    ):
        near(parity[1] / sum(parity) - 0.5, line["estimated_reverse_excess"])
        ref = [1 / 6, 1 / 6, 1 / 6, 0.5]
        prod = [1 / 9, 2 / 9, 2 / 9, 4 / 9]
        near(
            sum(
                (v / sum(coarse) - p) * math.log(q / p)
                for v, p, q in zip(coarse, ref, prod)
            ),
            line["held_modular_contrast"],
        )
    p = read("primary")["rows"][-1]
    hist = p["initial_frequency_counts"]
    near(
        sum(x * math.log(y) for x, y in zip(hist, (4 / 3, 2 / 3, 2))) / sum(hist),
        p["observed_conditional_information_log_score"],
    )
    for j in (0, 1):
        src = p["archived_port5_A_B_both"]
        near(
            (src[2][j] - src[1][j]) / sum(hist),
            p["archived_polarization_causal_effect"][j],
        )
    spec = read("spectral-cap")
    labels = (-1, 0, 0, 1)
    n = spec["held_variations"]["native"]["rows_per_arm"]
    eps = spec["endpoint_preserving_amplitude"]
    reference = spec["reference"][0]["raw_record_counts"]
    total = sum(map(sum, reference))
    native = spec["held_variations"]["native"]
    low, high = native["pair_word_banks"]
    slope = sum(
        (high[i][j] - low[i][j]) * (-math.log(v / total))
        for i, row in enumerate(reference)
        for j, v in enumerate(row)
        if v
    ) / (2 * eps * n)
    near(slope, native["measured_modular_change"])
    ext = native["exterior_word_banks"]
    signs = (1, -1, -1, 1)
    ext_slope = (
        -math.log(2)
        * sum(v * (b - a) for v, b, a in zip(signs, ext[1], ext[0]))
        / (2 * eps * n)
    )
    near(ext_slope, native["exterior_collar_slope_if_native"])

    def select(r):
        return sum(r[i][1] * labels[i] ** 2 for i in range(4))

    banks = spec["action_fluctuations"]["fixed_inventories"]["counts"]
    near(
        math.log(2) * (select(banks[1]) - select(banks[0])) / (2 * eps * n),
        spec["action_fluctuations"]["fixed_inventories"][
            "collar_prediction_nats_from_action_variance"
        ],
    )
    for i, v in enumerate(spec["reference"], 1):
        k = v["raw_record_counts"]
        near(math.log(k[1][0] / k[2][0]), v["centered_collar"])
        assert v["collar_99"][0] < -i * math.log(2) < v["collar_99"][1]
    recov = spec["dense_sparse"]["hidden_mark_recovery"]
    q = spec["dense_sparse"]["held_pair_reference_words"]
    guess = recov["alternating_fair_guess_minus"]
    misses = sum(
        z if j % 2 == 0 else k - z
        for row, g in zip(q, guess)
        for j, (k, z) in enumerate(zip(row, g))
    )
    assert misses == recov["witness_errors_fair"]
    assert recov["count_99"][0] < 7 / 18 < recov["count_99"][1]
    half_gap = (
        sum(sum(high[i]) for i in (0, 3)) - sum(sum(low[i]) for i in (0, 3))
    ) / (2 * n)
    near(half_gap, spec["one_endpoint_recovery"]["count_witness_half_gap"])
    for hand in read("cap-clocks")["clocks"]:
        blank, active = hand["quiet_active_calibration_hits"]
        contrast = (active - blank) / hand["calibration_samples"]
        arms = [sum(x["clicks_by_booking"]) for x in hand["held_arms"]]
        recovered = (arms[1] - arms[0]) / (2 * eps * hand["held_samples"] * contrast)
        near(recovered, hand["inferred_booking_slope"])
        assert hand["simultaneous_99"][0] < 0.5 < hand["simultaneous_99"][1]
    print(
        "Independent reductions passed for the Gibbs cap, booked-action fluctuation, exterior source and two recovery tests."
    )
    print(
        "Independent reductions passed for the signed, all-sign and archived work/consensus tests."
    )


if __name__ == "__main__":
    check()
