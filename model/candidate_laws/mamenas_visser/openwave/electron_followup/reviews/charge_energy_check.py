"""Reconstruct the charge, calorimetry and clock follow-up decisions without producer imports."""

import cmath
import gzip
import itertools
import json
import math
from pathlib import Path


OW = Path(__file__).resolve().parents[2]
if not (OW / "row_01/relational_charge").is_dir():
    # The per-row zip carries only that row's new studies.
    OW = Path(__file__).resolve().parents[1] / "studies"
CHARGE = OW / "row_01/relational_charge"
WORK = OW / "row_02/balanced_work"


def signed_effect(values):
    return (values["++"] + values["--"] - values["+-"] - values["-+"]) / 2


def charge_calculation(raw, setup, deposits):
    n = setup["starts_per_setting"]
    assert n == 2**24 and list(
        setup["constant_records"]["native_texture_regional_momentum_bins"]
    ) == [0, 0]
    results = []
    for spec in setup["experiments"]:
        lab = str(spec["seed"])
        panel = raw[lab]
        a, b = setup["sphere_rays"]
        overlap = sum(x * y for x, y in zip(a, b, strict=True))
        expected_minus = (1 - overlap**2) / 2
        determinant_sum = 0.0
        minus_conditional = 0.0
        for herald in (-1, 1):
            l, r = (a, b)
            if herald == -1:
                l, r = [
                    [
                        sum(x * y for x, y in zip(v, q, strict=True))
                        for v in setup["negative_turn"]
                    ]
                    for q in (a, b)
                ]
            v = [
                [(l[i] * r[j] + herald * r[i] * l[j]) / 2 for j in range(3)]
                for i in range(3)
            ]
            left, right = spec["positive_probe_imag"]
            coefficient = 0.0
            for i, k in itertools.combinations(range(3), 2):
                for j, m in itertools.combinations(range(3), 2):
                    coefficient -= (
                        4
                        * (v[i][j] * v[k][m] - v[i][m] * v[k][j])
                        * left[i][k]
                        * right[j][m]
                    )
            determinant_sum += coefficient
            if herald == -1:
                minus_conditional = coefficient / expected_minus
        amounts = {}
        local_max = 0
        for mode in ("native", "parked", "marginal_release", "scramble_right"):
            signs, lefts, rights, minus = {}, {}, {}, {}
            for hand in ("++", "+-", "-+", "--"):
                bins = panel["counts"][mode + "/" + hand]
                assert len(bins) == 128 and sum(bins) == n and min(bins) >= 0
                assert abs(sum(bins[:64]) / n - expected_minus) < 0.001
                product = [
                    1 if ((code >> 3) ^ code) & 1 == 0 else -1 for code in range(128)
                ]
                signs[hand] = sum(k * x for k, x in zip(bins, product, strict=True)) / n
                minus[hand] = sum(
                    k * x for k, x in zip(bins[:64], product[:64], strict=True)
                ) / sum(bins[:64])
                lefts[hand] = (
                    sum(k * (1 if (j >> 3) & 1 else -1) for j, k in enumerate(bins)) / n
                )
                rights[hand] = (
                    sum(k * (1 if j & 1 else -1) for j, k in enumerate(bins)) / n
                )
            amounts[mode] = signed_effect(signs)
            local_max = max(
                local_max, abs(signed_effect(lefts)), abs(signed_effect(rights))
            )
            if mode == "native":
                assert abs(amounts[mode] - determinant_sum) < 0.002415
                assert abs(signed_effect(minus) - minus_conditional) < 0.003752
            else:
                assert abs(amounts[mode]) < 0.002415
        assert local_max < 0.002415
        assert panel["rotors"]["texture"] == [[0, 0, n]]
        reporter = next(
            x for x in deposits["banks"].values() if str(x["prefix_seed"]) == lab
        )
        reporter_values = {}
        for wire in ("forward", "inverted", "fixed"):
            amounts_hand = {}
            for hand in ("++", "+-", "-+", "--"):
                matrix = reporter["counts"][wire + "/" + hand]
                prefix = panel["counts"]["native/" + hand]
                assert len(matrix) == len(prefix)
                amount = 0
                for j, (row, starts) in enumerate(zip(matrix, prefix, strict=True)):
                    booked, *k = row
                    equal = (((j >> 3) ^ j) & 1) == 0
                    visit_target = wire == "fixed" or (equal == (wire == "forward"))
                    # The fixed destination is common to every winding and sign.
                    assert (
                        booked
                        == deposits["hub_target_alternate"][1 if visit_target else 2]
                    )
                    assert len(k) == 6 and sum(k) == starts
                    target, other = k[1] + k[4], k[2] + k[5]
                    assert (
                        other
                        if booked == deposits["hub_target_alternate"][1]
                        else target
                    ) == 0
                    amount += target
                amounts_hand[hand] = amount / n
            reporter_values[wire] = signed_effect(amounts_hand)
            expected = (
                amounts["native"]
                * ({"forward": 0.25, "inverted": -0.25, "fixed": 0}[wire])
            )
            assert abs(reporter_values[wire] - expected) < 0.001208
        results.append([lab, amounts, reporter_values])
    return results


def mean(hist):
    return sum(i * n for i, n in enumerate(hist)) / sum(hist)


def calibrated_spectrum(bank):
    # Independently solve the centered Hermitian cubic, without using the stored roots.
    means = {k: mean(v) for k, v in bank["counts"].items()}
    h = [[0j] * 3 for _ in range(3)]
    for j in range(3):
        h[j][j] = means[str(j)] - j
        for i in range(j):
            middle = (means[str(j)] + means[str(i)]) / 2
            h[i][j] = complex(means[f"x{i}{j}"] - middle, middle - means[f"y{i}{j}"])
            h[j][i] = h[i][j].conjugate()
    center = sum(h[i][i].real for i in range(3)) / 3
    for i in range(3):
        h[i][i] -= center
    scale = math.sqrt(sum(abs(z) ** 2 for row in h for z in row) / 6)
    det = (
        h[0][0] * (h[1][1] * h[2][2] - h[1][2] * h[2][1])
        - h[0][1] * (h[1][0] * h[2][2] - h[1][2] * h[2][0])
        + h[0][2] * (h[1][0] * h[2][1] - h[1][1] * h[2][0])
    ).real
    phi = math.acos(max(-1, min(1, det / (2 * scale**3)))) / 3
    return sorted(
        center + 2 * scale * math.cos(phi + 2 * k * math.pi / 3) for k in range(3)
    )


def budget(data):
    old = data["prior"]
    ns = data["shots"]
    samples = ns["work"]
    nold = data["prior_shots"]
    maxres, shifts, rows, wrong, examples, controls = 0.0, [], 0, 0, [], []
    hoeff = lambda n: math.sqrt(math.log(2 * 16384 / 0.01) / (2 * n))
    sharp_total, returns = 0, []
    for lab, station in enumerate(data["stations"]):
        for port, x in station.items():
            spectrum = {
                int(k): calibrated_spectrum(v["active_calibration"])
                for k, v in x["edges"].items()
            }
            for k, levels in spectrum.items():
                assert (
                    max(
                        abs(a - b)
                        for a, b in zip(
                            levels,
                            x["edges"][str(k)]["active_calibration"]["readings"],
                            strict=True,
                        )
                    )
                    < 1e-9
                )
            for arm in x["edges"].values():
                recoil = arm["recoil"]
                for stock, initial in (("cold", 0), ("upper", 2)):
                    table = recoil[stock]["1"]["material_store"]
                    assert all(
                        n == 0 or m + b == initial + 2
                        for m, row in enumerate(table)
                        for b, n in enumerate(row)
                    )
                    count = sum(map(sum, table))
                    assert count == ns["check"]
                    sharp_total += count
                fractions = tuple(
                    recoil["return"][width]["target_yes_no"][0] / ns["check"]
                    for width in ("0", "1", "65")
                )
                assert fractions[0] == 1 and fractions[1] < fractions[2] < 1
                returns.append(fractions)
            for order, loads in x["orders"].items():
                ends = x["path"][::2] if order == "forward" else x["path"][::-2]
                bound = (
                    8 * math.sqrt(51) * hoeff(ns["calibration"])
                    + 6 * hoeff(nold)
                    + sum(2 * (spectrum[e][-1] - spectrum[e][0]) for e in ends)
                    * hoeff(samples)
                )
                for load, stops in loads.items():
                    predictions = []
                    for terms, e in zip(stops, ends, strict=True):
                        assert sum(n for _, n in terms) == samples
                        m = 0.0
                        for combined, n in terms:
                            setting, pair = divmod(combined, 10)
                            # Only the final comparison in this stopped history drives the meter.
                            code = setting % 8
                            plus1, plus2, cross = (
                                (code >> 2) & 1,
                                (code >> 1) & 1,
                                code & 1,
                            )
                            triggered = plus1 + plus2 > 2 * cross
                            assert triggered == (pair != 9)
                            if triggered:
                                i, j = divmod(pair, 3)
                                m += n * (spectrum[e][i] + spectrum[e][j])
                        predictions.append(m / samples)
                    hist = old[lab][port][order + "/native"][load]
                    assert sum(n for _, n in hist) == nold
                    terminal = (
                        sum(n * (i // 9 % 3 + i // 3 % 3 + i % 3) for i, n in hist)
                        / nold
                    )
                    initial = sum(1 if z == "L" else int(z) for z in load)
                    excess = terminal - initial
                    predicted = sum(predictions)
                    maxres = max(maxres, abs(excess - predicted))
                    rows += 1
                    wrong += abs(excess + predicted) > bound
                    assert abs(excess - predicted) <= bound
                    if port == "4" and load == "LL":
                        examples.append(
                            [lab, order, round(predicted, 8), round(excess, 8)]
                        )
            for stock in ("cartesian", "tracial", "return"):
                shifts.append(abs(mean(x["preparation"][stock]) - 1))
            clock = {}
            for stock in ("return", "tracial"):
                waves = []
                for stamp in ("0", "64"):
                    q = x["clock"][stock][stamp]
                    waves.append(
                        complex(*[(q[k][0] - q[k][1]) / sum(q[k]) for k in ("x", "y")])
                    )
                clock[stock] = (
                    cmath.phase(waves[1] / waves[0]),
                    *[abs(z) for z in waves],
                )
            assert (
                max(clock["tracial"][1:]) < 0.00379 and min(clock["return"][1:]) > 0.2
            )
            controls.append(
                (round(clock["return"][0], 5), round(max(clock["tracial"][1:]), 6))
            )
    assert (rows, wrong) == (192, 80) and maxres < 0.00260 and max(shifts) < 0.00072
    assert sharp_total == 134217728
    ranges = [(min(a[k] for a in returns), max(a[k] for a in returns)) for k in (1, 2)]
    return maxres, wrong, examples, max(shifts), controls, sharp_total, ranges


def main():
    if CHARGE.is_dir():
        counts = json.loads((CHARGE / "counts.json").read_bytes())
        source = json.loads((CHARGE / "results.json").read_bytes())
        report = json.loads((CHARGE / "reporter_counts.json").read_bytes())
        print("charge", charge_calculation(counts, source, report))
        edited = counts["740221"]["counts"]
        for hand in ("++", "-+"):
            a, b = "native/" + hand, "native/" + hand[0] + "-"
            edited[a], edited[b] = edited[b], edited[a]
        try:
            charge_calculation(counts, source, report)
        except AssertionError:
            print("changed handedness with all starts retained: rejected")
        else:
            raise ValueError("handedness mutation unexpectedly passed")
    if WORK.is_dir():
        data = json.loads(gzip.decompress((WORK / "records.json.gz").read_bytes()))
        print("work", budget(data))
        size = data["prior_shots"]
        hist = data["prior"][0]["4"]["forward/native"]["LL"]
        unchanged = {}
        for code, n in hist:
            key = 27 * (code // 27)
            unchanged[key] = unchanged.get(key, 0) + n
        data["prior"][0]["4"]["forward/native"]["LL"] = sorted(unchanged.items())
        assert sum(unchanged.values()) == size
        try:
            budget(data)
        except AssertionError:
            print(
                "changed terminal energy with histories and starts retained: rejected"
            )
        else:
            raise ValueError("terminal mutation unexpectedly passed")


if __name__ == "__main__":
    main()
