"""Recount the conserved material score, controls and ordinary readings with stdlib."""

import json
import math
from fractions import Fraction
from pathlib import Path
from statistics import correlation, fmean

HERE = Path(__file__).resolve().parent


def receipt(name):
    return json.loads((HERE / name).read_bytes())


def formation_recount():
    archive = receipt("formation-marker.json")
    total_marks = 0
    total_clicks = 0
    for panel in archive["readings"]:
        counts = panel["all_sites_sector_first_matches_last_matches"]
        n = len(counts)
        assert n == panel["sites"]
        a = [4 * x / 512 - 1 for _, x, _ in counts]
        b = [4 * x / 512 - 1 for _, _, x in counts]
        by_group = {}
        for i, (sector, _, _) in enumerate(counts):
            by_group.setdefault((i % 12, sector), []).append(i)
        perm = list(b)
        for group in by_group.values():
            for i, j in zip(group, group[-1:] + group[:-1]):
                perm[i] = b[j]
        true, wrong = correlation(a, b), correlation(a, perm)
        m = panel["matched_sites"]
        assert (
            abs(true - m["addressed"]["correlation"]) < 2e-9
            and abs(wrong - m["permuted"]["correlation"]) < 2e-9
        )
        ca, cb = fmean(a), fmean(b)
        cov = fmean((x - ca) * (y - cb) for x, y in zip(a, b))
        assert abs(cov - m["addressed"]["covariance"]) < 1e-9
        # Conditional on the histories, two independent banks have variance at
        # most 1/128. Chebyshev and a four-panel union bound cover all finite
        # address variances simultaneously with at least 99% probability.
        sig2 = 1 / 128
        radius = math.sqrt((0.5 * sig2 + sig2**2) / (n * (0.01 / 4)))
        lo, hi = cov - radius, cov + radius
        assert lo <= panel["audited_h_spatial_variance"] <= hi
        assert (lo > 0) == ("haar" in panel["source_file"])
        total_marks += panel["existing_AB_marks_reproduced"]
        total_clicks += panel["existing_polarization_clicks_reproduced"]
        print(
            "formation",
            panel["source_file"],
            "true / shuffled correlation",
            round(true, 5),
            round(wrong, 5),
            "99% simultaneous finite spatial variance interval",
            tuple(round(x, 6) for x in (lo, hi)),
        )
    print("archived signs and polarization clicks", total_marks, total_clicks)


def recount():
    experiment = receipt("polarization-records.json")
    n = experiment["n_per_arm"]
    b = experiment["bank"]
    alpha = 0.01
    family = 2 * 2 * 3 * 4 * 4
    width = math.sqrt(math.log(2 * family / alpha) / (2 * n))
    errors = 0
    native_calls = 0
    for lab in experiment["labs"]:
        for arm in lab["arms"]:
            for ep in arm["panels"].values():
                for reading in ep.values():
                    assert sum(row[0] for row in reading["prepared_pair_audit"]) == n
                    assert (
                        sum(row[1] for row in reading["prepared_pair_audit"])
                        == reading["tagged"]
                    )
                    assert (
                        sum(row[2] for row in reading["prepared_pair_audit"])
                        == reading["fresh_swap_minus"]
                    )
                    for levels, (tags, _) in zip(
                        reading["agreements_per_endpoint"],
                        reading["tag_counts_and_scored_errors"],
                    ):
                        assert all(0 <= k <= b for k, _ in levels)
                        assert sum(v for _, v in levels) == n
                        assert (
                            sum(v for k, v in levels if k > experiment["threshold"])
                            == tags
                        )
                native_calls += 2 * n
                errors += sum(
                    r[1] for r in ep["native"]["tag_counts_and_scored_errors"]
                )
        for epoch in ["0", "32"]:
            readings = [a["panels"][epoch] for a in lab["arms"]]
            results = {}
            for arm in ("native", "independent", "changed"):
                low, high = [
                    sum(row[1] for row in p[arm]["prepared_pair_audit"])
                    for p in readings
                ]
                q = math.log(2) * (low - high) / n
                lo, hi = q - math.log(2) * 2 * width, q + math.log(2) * 2 * width
                assert abs(q - lab["contrasts"][epoch][arm]["tagged"][0]) < 1e-9
                results[arm] = (low, high, round(q, 8))
                if arm == "native":
                    assert lo < math.log(2) / 12 < hi and lo > 0
                if arm != "native" and epoch == "32":
                    assert lo < 0 < hi
            print(
                f"seed {lab['seed']}, cycles {epoch}: low/high counts of {n}, calibrated nats",
                results,
            )
    assert errors == 0 and native_calls == 1048576
    print("native tag mistakes / calls", errors, "/", native_calls)
    bound = receipt("one-copy-bound.json")["fixed_measurement_contrast_bounds"]
    assert bound["16"]["frobenius"][0][1] * bound["16"]["frobenius"][1][1] < 0.003511
    assert bound["32"]["tv_upper"] == 0.00000274479
    clock = receipt("dilation-readings.json")
    for arm in clock["arms"]:
        for ri in arm:
            cube = ri["joint_counts"]
            n = sum(v for group in cube for row in group for v in row)
            m = sum(v for row in cube[1] for v in row)
            assert n == clock["n"] and m == ri["tagged_count"]
            em = [
                sum(
                    cube[1][i][j] * (i - 1 if port == 0 else j - 1)
                    for i in range(3)
                    for j in range(3)
                )
                / m
                for port in (0, 1)
            ]
            assert all(abs(x - p["mean"]) < 1e-8 for x, p in zip(em, ri["tagged"]))
            assert all(
                p["ordinary_interval"][0] <= 0 <= p["ordinary_interval"][1]
                for p in ri["tagged"]
            )
        print(
            "independent clock late tagged counts and signed line means",
            m,
            tuple(round(x, 6) for x in em),
        )
    ratios = clock["independent_volume_and_energy_receipts"]
    print(
        "shell insertion ratio, six-outcome fixed volume",
        ratios["insertion_volume_ratio"],
        ratios["matched_area_volume"][1],
    )
    native = receipt("native-clock-readings.json")
    sign_value = [2 * ((w & 1) - ((w >> 2) & 1)) for w in range(8)]
    for i, row in enumerate(
        native["reference_negative_word_counts_lower_middle_upper"]
    ):
        assert (
            sum(row) == native["histories_per_arm"]
            and sum(row[j] for j in range(8) if j & (1 << i)) == 0
        )
        assert (
            abs(sum(x * y for x, y in zip(row, sign_value)) / sum(row) - (i - 1))
            < 0.035
        )
    for arm in native["arms"]:
        for event in arm:
            group = event["joint_mark_words"][1]
            tagged = sum(v for row in group for v in row)
            assert tagged == event["tagged_count"]
            for j, meter in enumerate(event["tagged"]):
                mean = (
                    sum(
                        v * sign_value[(a, b)[j]]
                        for a, row in enumerate(group)
                        for b, v in enumerate(row)
                    )
                    / tagged
                )
                assert abs(mean - meter["mean"]) < 1e-8
                assert (
                    meter["ordinary_interval"][0] <= 0 <= meter["ordinary_interval"][1]
                )
        print(
            "native comparison late tagged count and ordinary energies",
            arm[-1]["tagged_count"],
            tuple(round(m["ordinary_clock_units"], 6) for m in arm[-1]["tagged"]),
        )
    for scenario in clock["finite_examples_at_normalized_V_and_E0_1"].values():
        second, pressure = Fraction(scenario["E1"]), Fraction(scenario["p"])
        assert (
            second - 1 == -pressure
            and 1 + 3 * pressure == scenario["rho_plus_3p_at_V0"]
        )
        assert (3 * second < 4) == (scenario["rho_plus_3p_at_V0"] > 0)
    print(
        "both active signs agree with the input record: E1/E0 = 1 or 5/3 at doubled V"
    )


if __name__ == "__main__":
    recount()
    formation_recount()
