"""Recompute the exposed Row 9 observer comparisons offline from bounded inputs."""

import argparse
from copy import deepcopy
import json
from math import asin, atan2, exp, expm1, fsum, hypot, isclose, isfinite, log, log1p, pi, sqrt
from pathlib import Path


HERE = Path(__file__).resolve().parent
LENGTHS = ("23", "45")
HOLDS = ("4", "9")
WIDTHS = ("2", "3")
EXCITED = "excited_parent"
COLD = "cold_parent"
CUT = "cut_restored_at_detector"
INJECTED = "injected_bath_on_cut"
ARMS = (EXCITED, COLD, CUT, INJECTED)
STOCK = "connected_bath_with_first_link_cut"
PRODUCT = "isolated_exchange_product"
ALPHA = 0.01
FAMILY = 400_000
SHOTS = 2**32
NUMERICAL_TOLERANCE = 2e-11
NATIVE_ROUNDING_AMPLITUDE = 4e-10
SCOPE = "exposed finite-model calculations and simulated count records"


def require(condition, detail):
    if not condition:
        raise ValueError(detail)


def keys(options, expected, detail):
    require(set(options) == set(expected), detail)


def finite_nonnegative(value):
    return type(value) in (float, int) and isfinite(value) and value >= 0


def probability(value):
    require(finite_nonnegative(value) and value <= 1, "Invalid probability")
    return value


def padded(center, pad):
    return max(0.0, center - pad), min(1.0, center + pad)


def amplitude_interval(weights, pad):
    lower, upper = weights
    return max(0.0, sqrt(lower) - pad)**2, min(1.0, (sqrt(upper) + pad)**2)


def excess(intervals):
    return intervals[EXCITED][0] - max(intervals[COLD][1], intervals[CUT][1])


def heralded_parent(data):
    meter = data["native_meter"]
    expected = [(1, 1), (1, -1), (-1, 1), (-1, -1)]
    histories = meter["four_initial_records"]
    require([(h["rail"], h["exchange"]) for h in histories] == expected,
            "Four fixed rail/exchange histories are required")
    weights = [probability(h["probability_from_lower_parent"]) for h in histories]
    require(all(isclose(w, 0.25, rel_tol=0, abs_tol=1e-10) for w in weights),
            "The upper and lower herald meter is unequal")
    residual = probability(meter["max_branch_operator_discrepancy"])
    error = meter["per_exchange_and_later_event_probability_allowance"]
    require(error == 1e-8 and 4 * residual < error,
            "The native meter misses its two-history probability allowance")
    # The exact ideal meter supplies one half per exchange sign. The allowance
    # bounds the sum of the two fine histories, using 2*||K-J|| on each.
    result = {}
    keys(data["panels"], LENGTHS, "The exposed herald guide pair is incomplete")
    for length in LENGTHS:
        panel = data["panels"][length]
        energy = panel["ordinary_mode_energy"]
        cutoff = 0.1 * panel["isolated_parent_energy"]
        require(0 < energy < cutoff, "The heralded mode misses the ordinary light cutoff")
        arms = panel["arms"]
        keys(arms, ("parent", "cold", "source_cut"), "A heralded causal arm is missing")
        limits = {}
        for name, record in arms.items():
            measured = probability(record["untouched_one_excitation_clock_then_vacuum_weight"])
            error_squared = probability(record["no_light_single_mode_physical_vacuum_tag_upper"])
            interval = amplitude_interval((measured, measured), sqrt(error_squared))
            limits[name] = max(0.0, 0.5 * interval[0] - error), min(1.0, 0.5 * interval[1] + error)
        lower_bound = limits["parent"][0] - max(limits["cold"][1], limits["source_cut"][1])
        require(lower_bound > 0, f"Heralded neutral light excess failed on {length} dimers")
        result[length] = {"lower_excess_per_original_start": lower_bound,
                          "mode_energy": energy, "light_cutoff": cutoff}
    return result


def model_weight(value):
    require(type(value) in (int, float) and isfinite(value)
            and -NUMERICAL_TOLERANCE <= value <= 1 + NUMERICAL_TOLERANCE,
            "Unbounded nominal probability")
    return max(0.0, min(1.0, value))


def sensitivity_case(config, stock, clock):
    labels = config["included_frequency_labels"]
    step = 2*pi / 2048
    cutoff = 0.1 * config["native_parent_gap_times_period"]
    require(0 < cutoff < pi, "Missing independently measured Fourier cutoff")
    expected = [config["antecedent_label"]]
    if clock == "all_positive":
        expected = [j * step for j in range(1, int(cutoff / step) + 1) if j * step < cutoff]
    require(len(labels) == len(expected) > 0
            and all(isclose(a, b, rel_tol=0, abs_tol=1e-14)
                    for a, b in zip(labels, expected, strict=True)),
            "Incomplete or aliased positive Fourier outcomes")
    prep_error = probability(config["connected_stock_preparation_amplitude_error"])
    opening = probability(config["opening_amplitude_error"])
    keys(config["arms"], ARMS, "A clock and stock control arm is missing")
    intervals, uncorrected = {}, {}
    for name in ARMS:
        arm = config["arms"][name]
        merged = arm["merged_charge_clock_vacuum_model_weights"]
        pieces = arm["clock_and_vacuum_by_label_and_charge"]
        require(len(merged) == 3 and all(len(q) == 3 for q in merged)
                and len(pieces) == len(labels)
                and all(len(label) == 3 and all(len(q) == 2 for q in label) for label in pieces),
                "Incomplete charge, clock or vacuum outcomes")
        for q, charge in enumerate(merged):
            for outcome in (0, 1):
                expected_weight = fsum(model_weight(label[q][outcome]) for label in pieces)
                require(isclose(model_weight(charge[outcome]), expected_weight,
                                rel_tol=0, abs_tol=NUMERICAL_TOLERANCE),
                        "The disjoint Fourier label probabilities fail to merge")
        total = model_weight(fsum(fsum(model_weight(v) for v in q) for q in merged))
        accepted = model_weight(merged[1][0])
        physical = probability(arm["original_stock_physical_amplitude_error"])
        if stock == PRODUCT:
            physical -= prep_error
            require(physical >= 0, "Missing physical allowance for isolated product stock")
        brightness = probability(arm["off_light_mode_amplitude_upper"])
        pad = sqrt(total) * (brightness + opening) + physical
        intervals[name] = amplitude_interval((accepted, accepted), pad)
        uncorrected[name] = accepted
    return {
        "lower_excess_per_original_start": excess(intervals),
        "hot_neutral_clock_and_vacuum_weight": uncorrected[EXCITED],
        "hot_preopening_light_lower_bound": intervals[EXCITED][0],
        "fourier_labels": len(labels),
    }


def stock_clock_results(data):
    keys(data, LENGTHS, "Exposed clock lengths are incomplete")
    result = {}
    for length in LENGTHS:
        holds = data[length]
        keys(holds, HOLDS, "Exposed clock waits are incomplete")
        result[length] = {}
        for clock in ("antecedent", "all_positive"):
            comparisons = []
            for stocks in holds.values():
                keys(stocks, (STOCK, PRODUCT), "Exposed stock alternatives are incomplete")
                for stock, widths in stocks.items():
                    keys(widths, WIDTHS, "Exposed aperture alternatives are incomplete")
                    for config in widths.values():
                        keys(config, ("antecedent", "all_positive"), "A clock control is missing")
                        comparisons.append(sensitivity_case(config[clock], stock, clock))
            supported = all(v["lower_excess_per_original_start"] > 0 for v in comparisons)
            if length == "23" or clock == "antecedent":
                require(supported, f"{length} dimer {clock} clock failed the exposed light excess")
            else:
                require(not supported and all(
                    v["hot_neutral_clock_and_vacuum_weight"] > 0
                    and v["hot_preopening_light_lower_bound"] == 0 for v in comparisons
                ), "The broad 45 dimer test must preserve its nonzero response and inconclusive attribution")
            result[length][clock] = {
                "configurations": len(comparisons),
                "disposition": "resolved" if supported else "inconclusive",
                "range_of_lower_excesses_per_original_start": [
                    min(v["lower_excess_per_original_start"] for v in comparisons),
                    max(v["lower_excess_per_original_start"] for v in comparisons),
                ],
                "fourier_labels": comparisons[0]["fourier_labels"],
            }
    return result


def count_interval(count):
    # Independent conservative inversion of the directed Bernoulli Chernoff
    # bound; the complete tape uses exact Clopper-Pearson inversion instead.
    require(type(count) is int and 0 <= count <= SHOTS, "Malformed simulated count")
    radius = log(2 * FAMILY / ALPHA) / SHOTS
    if count == 0:
        return 0.0, -expm1(-radius)
    if count == SHOTS:
        return exp(-radius), 1.0
    p = count / SHOTS

    def outside(q):
        divergence = p * log(p / q) + (1 - p) * (log1p(-p) - log1p(-q))
        return divergence > radius

    lo, hi = 0.0, p
    for _ in range(52):
        middle = (lo + hi) / 2
        if outside(middle):
            lo = middle
        else:
            hi = middle
    lower = max(0.0, lo - 2e-15)
    lo, hi = p, 1.0
    for _ in range(52):
        middle = (lo + hi) / 2
        if outside(middle):
            hi = middle
        else:
            lo = middle
    return lower, min(1.0, hi + 2e-15)


def parent_phase_lower(counts):
    size = 11
    require(len(counts) == 2 * size, "Missing isolated-parent clock quadratures")
    estimates = [2 * z / SHOTS - 1 for z in counts]
    errors = [max(abs(2 * lo - 1 - value), abs(2 * hi - 1 - value))
              for z, value in zip(counts, estimates, strict=True)
              for lo, hi in [count_interval(z)]]
    centers = list(zip(estimates[:size], estimates[size:], strict=True))
    radii = [hypot(x, y) for x, y in zip(errors[:size], errors[size:], strict=True)]
    require(all(0 <= r < hypot(*c) for r, c in zip(radii, centers, strict=True)),
            "The independently counted clock cannot resolve a phase")
    angles = [asin(r / hypot(*c)) + NATIVE_ROUNDING_AMPLITUDE
              for r, c in zip(radii, centers, strict=True)]
    require(3 * max(angles) < pi, "Aliased isolated-parent clock")
    phase = atan2(centers[0][1], centers[0][0])
    require(0 < phase - angles[0] < phase + angles[0] < pi/2,
            "Missing positive near-zero parent clock branch")
    for xy in centers[1:]:
        local = atan2(xy[1], xy[0])
        phase = local + 2 * pi * round((2*phase - local) / (2*pi))
    return (phase - angles[-1]) / (2**(size - 1)) - NATIVE_ROUNDING_AMPLITUDE


def scoped_joint(row, basis):
    charges = row["charge_model_weights"]
    counts = row["charge_simulated_counts"]
    require(len(charges) == len(counts) == 3, "A physical charge sign is missing")
    pad = probability(row["sampling_grid_l1"])
    require(pad < NUMERICAL_TOLERANCE
            and all(model_weight(v) >= 0 for v in charges)
            and all(type(k) is int and 0 <= k <= SHOTS for k in counts)
            and sum(counts) <= SHOTS,
            "A joint aperture count or numerical allowance is invalid")
    model = model_weight(row["neutral_clock_vacuum_probe_return_model_weight"])
    observed = row["neutral_clock_vacuum_probe_return_simulated_count"]
    require(model <= charges[1] + NUMERICAL_TOLERANCE
            and type(observed) is int and 0 <= observed <= counts[1],
            "Joint clock, vacuum and probe record exceeds the neutral branch")
    charged_vacuum = row["charged_vacuum_model_weights"]
    require(len(charged_vacuum) == 2
            and all(model_weight(x) <= NUMERICAL_TOLERANCE for x in charged_vacuum)
            and row["charged_vacuum_simulated_counts"] == [0, 0],
            "A charged branch entered the complete neutral vacuum tag")
    if basis == "model":
        return padded(model, pad), padded(model_weight(fsum(charges)), pad)
    lo, hi = count_interval(observed)
    _, high_total = count_interval(sum(counts))
    return (max(0.0, lo - pad), min(1.0, hi + pad)), (0, min(1.0, high_total + pad))


def aperture_intervals(mouth, read, basis, arms):
    bright = probability(mouth["brightness"])
    opening = probability(mouth["opening"])
    result = {}
    for name in arms:
        arm = mouth["arms"][name]
        accepted, weight = scoped_joint(arm["reads"][read], basis)
        pad = sqrt(weight[1]) * (bright + opening) + probability(arm["physical_amplitude_error"])
        result[name] = amplitude_interval(accepted, pad)
    return result


def far_comparison(mouth, omitted_far_hot, basis):
    high = aperture_intervals(mouth, "far_upper", basis, ARMS)
    low = aperture_intervals(mouth, "far_lower", basis, (EXCITED,))[EXCITED]
    reference = mouth["far_upper_on_prepared_light_reference"]
    if basis == "model":
        width = padded(probability(reference["model_weight"]), NATIVE_ROUNDING_AMPLITUDE)
    else:
        width = count_interval(reference["simulated_count"])
    a, b = high[EXCITED], low
    # The off-diagonal contribution is convex in the calibration weight,
    # so its maximum over the independent calibration interval is at an end.
    reassigned = max(0.0, *(
        (1 - w)*a[1] + w*b[1] - w*(1 - w)*omitted_far_hot
        for w in width
    ))
    return {
        "upper_far_joint_excess": excess(high),
        "upper_far_after_mode_selection": a[0] - reassigned,
        "both_far_signs_after_mode_selection": a[0] + b[0] - 2*reassigned,
    }


def calibration(mouth, cutoff_phase, period, n, full):
    lines = mouth["positive_light_lines"]
    energy = mouth["ordinary_energy"]
    residual = energy["mode_residual"] + 2e-13
    gap = energy["separation_from_other_rotations"]
    require(0 < residual < gap/2, "Unresolved ordinary-energy perturbation bound")
    radius = 4 * (n + 1) * 200 * residual / (gap - 2 * residual) + 2e-10
    low, high = energy["center"] - radius, energy["center"] + radius
    cutoff = cutoff_phase / period
    if full:
        require(len(lines) == 1 and 0 < lines[0] < cutoff_phase and 0 < low < high < cutoff,
                "Native aperture does not have a single calibrated ordinary light line")
    else:
        require(lines == [] and low > cutoff > 0,
                "Half-duty mobile control no longer exceeds the light cutoff")
    sign_counts = mouth["signed_clock_reference_counts"]
    keys(sign_counts, ("-2", "2"), "The independent signed standards are incomplete")
    require(all(count_interval(k)[0] > 0.01 for k in sign_counts.values()),
            "An independent signed clock is unresolved")
    hot = mouth["arms"][EXCITED]
    charged = hot["reads"]["lower"]
    scoped_joint(charged, "model")
    require(all(
        sqrt(max(0, charged["charge_model_weights"][i] - charged["sampling_grid_l1"]))
        > hot["physical_amplitude_error"] for i in (0, 2)
    ), "A signed physical aperture outcome is dark")
    forward, severed = mouth["handoff_simulated_return_counts"]
    motion = 2 * (count_interval(forward)[0] - count_interval(severed)[1])
    require(motion > 0.01, "Matched mobile control lost the native neighbor handoff")
    return {"energy_interval": [low, high], "light_cutoff": cutoff,
            "handoff_excess_lower": motion}


def one_aperture(mouth, cutoff_phase, period, length, hold, full):
    keys(mouth["arms"], ARMS, "A physical aperture control is missing")
    result = calibration(mouth, cutoff_phase, period, int(length), full)
    if full:
        for basis in ("model", "simulated_counts"):
            lower = aperture_intervals(mouth, "lower", basis, ARMS)
            neither = aperture_intervals(mouth, "neither", basis, ARMS)
            light, omitted = excess(lower), excess(neither)
            require(light > 0 and lower[INJECTED][0] > 0,
                    "The primary signed aperture light excess or its injected standard failed")
            require(omitted <= 0, "The omitted-read comparison must remain unresolved")
            far = far_comparison(mouth, lower[EXCITED][0], basis)
            require(far["upper_far_joint_excess"] > 0
                    and far["both_far_signs_after_mode_selection"] > 0,
                    "The joint far or combined-sign light comparison failed")
            resolved = far["upper_far_after_mode_selection"] > 0
            require(resolved == ((length, hold) != ("45", "9")),
                    "The separately bounded upper-far result changed")
            result[basis] = {
                "lower_light_excess_per_original_start": light,
                "both_exchange_reads_omitted_excess": omitted,
                **far,
            }
    return result


def aperture_results(data):
    keys(data, HOLDS, "Exposed aperture waits are incomplete")
    result = {}
    for hold, panels in data.items():
        keys(panels, LENGTHS, "Exposed aperture lengths are incomplete")
        for length, settings in panels.items():
            keys(settings, ("1", "0.5"), "Missing matched half-duty aperture control")
            for duty, setting in settings.items():
                keys(setting["mouths"], WIDTHS, "Exposed aperture mouths are incomplete")
                anchor = setting["calendar"]
                period = anchor["period"]
                require(finite_nonnegative(period) and period > 0, "Invalid native calendar period")
                cutoff = 0.1 * parent_phase_lower(anchor["independent_parent_clock_simulated_return_counts"])
                for width, mouth in setting["mouths"].items():
                    result[f"{length}:{hold}n:{width}:{duty}"] = one_aperture(
                        mouth, cutoff, period, length, hold, duty == "1"
                    )
    return result


def analyze(data):
    require(data["schema"] == 1 and data["scope"] == SCOPE
            and data["shot_budget"] == SHOTS and data["confidence_family_limit"] == FAMILY,
            "This headline accepts only the fixed exposed development terms")
    axis = data["outcome_index"]
    exchange_axes = {
        "both": [[1, -1], [1, -1]],
        "parent_only": [[1, -1], [None]],
        "far_only": [[None], [1, -1]],
        "neither": [[None], [None]],
    }
    require(axis["measurements"] == exchange_axes
            and axis["receiving_charge"] == [-2, 0, 2]
            and axis["complement_charge_given_exact_balance"] == [2, 0, -2]
            and axis["clock_and_vacuum"] == ["clock_and_vacuum", "clock_and_nonvacuum", "clock_refusal"]
            and axis["external_probe_exit_word"] == ["20", "02"],
            "The joint event fixes both charge signs, vacuum and the timed probe outcome")
    return {
        "scope": SCOPE,
        "heralded_parent": heralded_parent(data["heralded_parent"]),
        "stock_and_clock": stock_clock_results(data["clock_stock_comparisons"]),
        "apertures": aperture_results(data["aperture_comparisons"]),
    }


def check(directory=HERE):
    """Return calculated comparisons or raise if any advertised exposed result fails."""
    return analyze(json.loads((Path(directory) / "inputs.json").read_bytes()))


def scientific_failure_test(directory):
    data = json.loads((Path(directory) / "inputs.json").read_bytes())
    herald = deepcopy(data["heralded_parent"])
    arm = herald["panels"]["23"]["arms"]["parent"]
    arm["untouched_one_excitation_clock_then_vacuum_weight"] = 0
    try:
        heralded_parent(herald)
    except ValueError as error:
        require(str(error) == "Heralded neutral light excess failed on 23 dimers",
                f"Unexpected herald failure: {error}")
    else:
        raise ArithmeticError("Removing the neutral herald signal did not fail")

    stages = data["aperture_comparisons"]
    raw = stages["4"]["23"]["1"]["mouths"]["2"]["arms"][EXCITED]["reads"]["lower"]
    # Move the accepted weight/counts to nonvacuum within the same charge bank.
    raw["neutral_clock_vacuum_probe_return_model_weight"] = 0
    raw["neutral_clock_vacuum_probe_return_simulated_count"] = 0
    try:
        analyze(data)
    except ValueError as error:
        require(str(error) == "The primary signed aperture light excess or its injected standard failed",
                f"Unexpected joint aperture failure: {error}")
    else:
        raise ArithmeticError("The altered vacuum comparison passed")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path, default=HERE, nargs="?")
    parser.add_argument("--self-test", action="store_true")
    args = parser.parse_args()
    result = check(args.directory)
    if args.self_test:
        scientific_failure_test(args.directory)
        result["scientific_failure_tests"] = "both removed vacuum signals detected"
    print(json.dumps(result, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
