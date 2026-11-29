"""Reduce the ordinary calibration banks and ACT histories in this packet."""

from fractions import Fraction
import json
from math import asinh, comb, floor, fsum, isclose, log, pi, sqrt
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
DATA = HERE / "data"


def read(name):
    return json.loads((DATA / name).read_bytes())


def bounds_product(left, right):
    corners = [a * b for a in left for b in right]
    return min(corners), max(corners)


def coefficient_certificate(calibration):
    """An independent rational perturbation bound for the ordinary controls."""
    matrix = [
        [tuple(map(Fraction, entry)) for entry in row]
        for row in calibration["selected_control_column_intervals"]
    ]
    n = len(matrix)
    mid = [[(a + b) / 2 for a, b in row] for row in matrix]
    radius = [[(b - a) / 2 for a, b in row] for row in matrix]
    augmented = [
        row + [Fraction(i == j) for j in range(n)] for i, row in enumerate(mid)
    ]
    for j in range(n):
        pivot = next(i for i in range(j, n) if augmented[i][j])
        augmented[pivot], augmented[j] = augmented[j], augmented[pivot]
        divisor = augmented[j][j]
        augmented[j] = [v / divisor for v in augmented[j]]
        for i, row in enumerate(augmented):
            if i != j:
                augmented[i] = [
                    v - row[j] * z for v, z in zip(row, augmented[j], strict=True)
                ]
    inverse = [row[n:] for row in augmented]
    relative = max(
        sum(abs(c) * sum(r) for c, r in zip(row, radius, strict=True))
        for row in inverse
    )
    assert (
        relative
        <= Fraction(calibration["coefficient_certificate"]["neumann_norm_upper"])
        < 1
    )
    outputs = [
        tuple(map(Fraction, v))
        for v in calibration["selected_control_response_intervals"]
    ]
    centres = []
    for row in inverse:
        products = [
            bounds_product((q, q), y) for q, y in zip(row, outputs, strict=True)
        ]
        centres.append((sum(a for a, _ in products), sum(b for _, b in products)))
    extension = relative * max(abs(v) for z in centres for v in z) / (1 - relative)
    for (lo, hi), printed in zip(
        centres, calibration["coefficient_intervals"], strict=True
    ):
        assert printed[0] <= lo - extension and hi + extension <= printed[1]
    for control, (lo, hi) in zip(
        calibration["calibration_controls"], outputs, strict=True
    ):
        left, right = calibration["acquisition"][control]["interval"]
        assert float(lo) <= left + 1e-12 and float(hi) >= right - 1e-12


def uniform_work():
    study = read("regional_calibration.json")
    actions = read("regional_action.json")
    bank = study["binary_score_readout"]
    trials = bank["trials_per_source_sign"]
    bound = bank["bound"]
    step = float(study["source_step"])
    sample = 2 * bound / step * sqrt(log(2 * 28 / 0.01) / (2 * trials))
    assert trials == 2**68 and bank["simultaneous_sampling_coverage"] == 0.99
    central_collar = actions["action_responses"]
    assert (
        abs(
            sum(
                central_collar[k]["collar_product"]
                for k in ("exchange", "site", "contact_diagonal")
            )
        )
        < 1e-14
    )
    checks = {}
    for target, family in study["cases"].items():
        for name, calibration in family.items():
            readings = calibration["acquisition"]
            assert len(readings) == 13
            for record in readings.values():
                minus, plus = sorted(record["records"], key=lambda x: x["source_sign"])
                assert (minus["source_sign"], plus["source_sign"]) == (-1, 1)
                assert all(
                    r["score_plus"] + r["score_minus"] == trials for r in (minus, plus)
                )
                estimate = (
                    Fraction(plus["score_plus"] - minus["score_plus"], trials)
                    * bound
                    / step
                )
                assert isclose(estimate, record["estimate"], abs_tol=2e-10)
                assert isclose(sample, record["sampling_halfwidth"], rel_tol=2e-12)
                error = sample + record["native_operator_halfwidth"]
                assert record["interval"][0] <= estimate - error + 3e-10
                assert record["interval"][1] >= estimate + error - 3e-10
            coefficients = calibration["coefficient_intervals"]
            held = calibration["held_collar_prediction"]
            source = calibration["held_collar_target"]
            assert source == actions["complete_collar_entropy_interval"]
            assert len(calibration["calibration_controls"]) == len(coefficients)
            assert all(x in readings for x in calibration["calibration_controls"])
            coefficient_certificate(calibration)
            columns = calibration["held_native_column_intervals"]
            terms = [
                bounds_product(a, b) for a, b in zip(columns, coefficients, strict=True)
            ]
            low = sum(x for x, _ in terms)
            high = sum(x for _, x in terms)
            assert max(abs(held[0] - low), abs(held[1] - high)) < 4e-10
            difference = calibration["held_prediction_minus_target"]
            assert (
                max(
                    abs(held[0] - source[1] - difference[0]),
                    abs(held[1] - source[0] - difference[1]),
                )
                < 5e-10
            )
            checks[f"{target}/{name}"] = {
                "predicted": held,
                "observed": source,
                "separated": held[1] < source[0] or held[0] > source[1],
            }
    assert checks["complete_entropy/uniform_action"]["separated"]
    assert checks["complete_entropy/with_registered_volume"]["separated"]
    return checks


def radial_work():
    """Independent check using enclosed cell meters and the registered calibrators."""
    from collections import deque

    cert = read("regional_radial.json")

    def rationals(name):
        return json.loads((DATA / name).read_text(), parse_float=Fraction)

    calib = rationals("regional_calibration.json")["cases"]["complete_entropy"][
        "with_registered_volume"
    ]
    radar = rationals("regional_volume.json")
    pad = Fraction(1, 10**12)
    scores, volumes = [], []
    for name in cert["ordinary_directions"]:
        lo, hi = calib["acquisition"][name]["interval"]
        hw = calib["complete_entropy_semantic_halfwidths"][name] + pad
        scores.append((lo - hw, hi + hw))
        parity, axis = name.split("_one_head_axis")
        key = parity.removeprefix("parity") + "/" + axis
        a, b = radar["derivative_intervals"][radar["coordinate_order"].index(key)]
        volumes.append((a - pad, b + pad))

    def bound(weights, intervals, upper):
        return sum(
            w * v[int((w > 0) == upper)]
            for w, v in zip(weights, intervals, strict=True)
        )

    count = cert["cell_count"]
    adjacent = [set() for _ in range(count)]
    for a, b in cert["handoffs"]:
        adjacent[a].add(b)
        adjacent[b].add(a)
    assert count == 80 and all(len(n) == 3 for n in adjacent)
    cells = cert["cell_response_floor"]
    assert (
        cert["meter_places"] == 150
        and len(cells) == count
        and all(len(c) == 12 for c in cells)
    )
    for column in zip(*cells, strict=True):
        assert sum(column) - count <= 0 <= sum(column) + 2 * count
    cases = {(r["centre"], r["gain_sign"], r["volume_sign"]): r for r in cert["cases"]}
    assert len(cases) == len(cert["cases"]) == 4 * count
    margins = []
    for centre in range(count):
        distance = {centre: 0}
        todo = deque([centre])
        while todo:
            c = todo.popleft()
            for neighbour in adjacent[c] - distance.keys():
                distance[neighbour] = distance[c] + 1
                todo.append(neighbour)
        assert len(distance) == count
        diameter = max(distance.values())
        assert diameter <= cert["diameter_in_handoffs"] == 11
        balls = []
        for radius in range(diameter):
            outside = distance[0] <= radius
            subset = [i for i in range(count) if (distance[i] > radius) == outside]
            n = len(subset)
            box = [
                (
                    sum(cells[i][j] for i in subset) - n,
                    sum(cells[i][j] for i in subset) + 2 * n,
                )
                for j in range(12)
            ]
            balls.append([(-hi, -lo) for lo, hi in box] if outside else box)
        for sign in (-1, 1):
            for vsign in (-1, 1):
                case = cases[centre, sign, vsign]
                weights = case["contrast"]
                assert len(weights) == 12 and all(type(w) is int for w in weights)
                assert all(
                    bound([sign * w for w in weights], b, True) < 0 for b in balls
                )
                assert bound([vsign * w for w in weights], volumes, True) < 0
                margin = bound(weights, scores, False) / sum(abs(w) for w in weights)
                assert int(margin * 10**9) == case["lower_nats_floor_1e9"] > 0
                margins.append(margin)
    return dict(
        centres=count,
        signed_cases=len(cases),
        minimum_disagreement_nats_floor_1e9=int(min(margins) * 10**9),
    )


def sky_histories():
    lens = runpy.run_path(str(HERE / "lensing.py"))
    obs = [row[0] for row in lens["table"]("clkk_bandpowers_act.txt")[2:-6]]
    covariance = [
        [v * 791 / 780 for v in row[2:-6]]
        for row in lens["table"]("covmat_act_cmbmarg.txt")[2:-6]
    ]
    lower = lens["cholesky"](covariance)
    study = read("growth_history.json")
    assert len(obs) == 10 and study["ACT"]["observed"] == obs
    assert all(
        isclose(v, w, rel_tol=2e-14)
        for row, line in zip(
            covariance, study["ACT"]["effective_covariance"], strict=True
        )
        for v, w in zip(row, line, strict=True)
    )
    witness = study["representatives"]["two_bump"]
    checks = {}
    predictions = {key: witness[key] for key in ("limber", "full_spherical")}
    predictions.update(study["controls"])
    for name, row in predictions.items():
        residual = [a - b for a, b in zip(obs, row["predicted"], strict=True)]
        distance = fsum(x * x for x in lens["whiten"](lower, residual))
        assert isclose(distance, row["covariance_distance"], rel_tol=2e-12)
        checks[name] = distance
    assert isclose(
        checks["full_spherical"],
        witness["full_spherical"]["official_minus_two_loglike"],
        rel_tol=2e-12,
    )
    assert checks["full_spherical"] < checks["released_CAMB_reference"] < 19

    # This polynomial bounds every positive high-redshift Limber mixture in the
    # specified fourteen cube populations. Verify its subdivision against
    # every column of the released binning matrix, using rational arithmetic.
    cert = read("growth_certificate.json")
    proof = runpy.run_path(str(DATA / "growth_certify.py"))
    rows = proof["read_rows"]
    bins = rows(DATA / "act_lensing/binning_matrix_act.txt")[2:-6]
    y = [row[0] for row in rows(DATA / "act_lensing/clkk_bandpowers_act.txt")[2:-6]]
    C = [
        [v * Fraction(791, 780) for v in row[2:-6]]
        for row in rows(DATA / "act_lensing/covmat_act_cmbmarg.txt")[2:-6]
    ]
    _, window = proof["polynomial_certificate"](bins, cert["tree"])
    assert window == cert["window"] and Fraction(window["maximum_support_upper"]) <= 0
    dual = cert["dual"]
    surplus = proof["dot"](dual, y)
    variance = proof["variance"](dual, C)
    separated = surplus**2 / variance
    assert (
        dual == proof["DUAL"]
        and surplus > 0
        and separated == Fraction(cert["covariance_distance_lower_exact"]) > 19
    )
    assert proof["distance_lower"](Fraction(21, 100)) > Fraction(
        cert["maximum_pool_side_mpc_upper"]
    ) / Fraction(cert["theta_max"])
    assert (
        len(study["models"]) == len(cert["finite_support_and_multiplier_bounds"]) == 14
    )
    for name, model in study["models"].items():
        bound = Fraction(
            cert["finite_support_and_multiplier_bounds"][name][
                "witness_growth_squared_upper_exact"
            ]
        )
        allowed = model["bounded_fixed_mean"]
        assert (bound < 1) == allowed["admitted"]
        if allowed["admitted"]:
            assert allowed["predicted"] == witness["full_spherical"]["predicted"]
            assert 0 <= model["history"]["core_peak_g"] <= sqrt(float(bound)) < 1
    assert study["models"]["atomic/64"]["bounded_fixed_mean"]["admitted"]
    checks["high_redshift_Limber_lower"] = float(separated)
    return checks


def held_native_history(history):
    banks = read("growth_native_counts.json")
    lag = banks["held_lag"]
    n = lag["trials"]
    radius = sqrt(
        log(8 * len(lag["rows"]) / banks["error_budget"]["lag_joint_cells"]) / (2 * n)
    )
    for sweep, row in lag["rows"].items():
        counts = row["joint_counts"]
        assert sum(counts) == n and row["fuel_record_changes"] == 0
        lo = [max(0, k / n - radius) for k in counts]
        hi = [min(1, k / n + radius) for k in counts]
        covariance = history["watched"][sweep]["lag_covariance"]
        assert (
            lo[3] - (hi[2] + hi[3]) * (hi[1] + hi[3])
            <= covariance
            <= hi[3] - (lo[2] + lo[3]) * (lo[1] + lo[3])
        )

    relay = banks["relay_endpoints"]["rows"]
    settings = sum(len(r["successes"]) for r in relay.values())
    lower_excess = []
    for sweep, row in relay.items():
        n = row["trials_per_bank"]
        radius = sqrt(
            log(2 * settings / banks["error_budget"]["relay_probabilities"]) / (2 * n)
        )
        probabilities = history["watched"][sweep]["endpoint_relay_probabilities"]
        for probe in (1, 2):
            fractions = []
            for i, arm in enumerate(("original", "source")):
                rate = row["successes"][f"{arm}/probe{probe}"] / n
                assert abs(rate - probabilities[i][3 + probe]) <= radius
                fractions.append(rate)
            if sweep == "16":
                lower_excess.append(fractions[1] - fractions[0] - 2 * radius)
    assert len(lower_excess) == 2 and min(lower_excess) > 0
    exchange = banks["stationary_births"]["exchange_only_control"]
    assert exchange["trials"] == 2**19 and exchange["flags_changed"] == 0
    return {
        "held_lags": len(lag["rows"]),
        "relay_settings": settings,
        "sweep_16_repair_excess_lower_by_probe": lower_excess,
    }


def cosmic_clock_choices(clock):
    examples = read("growth_native_embeddings.json")
    matter = examples["supplied_background"]["Omega_m"]
    vacuum = examples["supplied_background"]["Omega_Lambda"]
    assert examples["supplied_background"]["curvature"] == 0 and isclose(
        matter + vacuum, 1
    )
    phase_low, phase_high = clock["settings"]["8"]["phase_per_appointment_interval_rad"]

    def age(z):
        return 2 * asinh(sqrt(vacuum / matter) / (1 + z) ** 1.5) / (3 * sqrt(vacuum))

    today = {}
    for row in examples["rows"]:
        delta = age(row["redshift"]) - age(row["supplied_birth_redshift"])
        ratio = row["supplied_H0_over_native_gap"]
        sweeps = [floor(delta / (3 * ratio * phi)) for phi in (phase_high, phase_low)]
        assert sweeps == row["clock_calibration_sweep_interval"]
        if row["redshift"] == 0 and row["supplied_birth_redshift"] == 1:
            today[str(ratio)] = list(
                map(float, map(Fraction, row["third_contact_relay_contrast_interval"]))
            )
    assert today["0.01"][0] > 0 > today["0.0001"][1]
    assert examples["local_likelihood_ratio_between_embeddings"] == 1
    assert examples["cosmic_ratio_measured_by_this_protocol"] is None
    return today


def native_history():
    record = read("growth_native.json")
    clock, history = record["clock"], record["histories"]
    for setting in clock["settings"].values():
        lower, upper = setting["phase_per_appointment_interval_rad"]
        assert lower < pi / 2 < upper
        low_energy, high_energy = setting["eigenenergies"]
        assert high_energy - low_energy == 1
    assert clock["appointments_per_sweep"] == 3
    assert clock["measured_cosmic_H0_to_native_frequency_ratio"] is None

    mean = second = Fraction()
    for group in history["source_classes"]:
        k = group["fuel"]
        weight = Fraction(comb(4, k) * 15 ** (4 - k), 16**4)
        assert Fraction(group["initial_weight"]) == weight
        rate = Fraction(group["flag_probability"])
        mean += weight * rate
        second += weight * rate**2
    variance = mean * (1 - mean)
    plateau = second - mean**2
    assert Fraction(history["equal_time_flag_variance"]) == variance
    assert Fraction(history["stationary_lag_limit"]) == plateau
    assert (
        Fraction(history["exchange_only"]["flag_lag_covariance_constant"]) == variance
    )
    relay = {}
    for sweep in ("0", "16", "512"):
        panel = history["watched"][sweep]
        original, repaired = panel["endpoint_relay_probabilities"]
        difference = repaired[-1] - original[-1]
        lo, hi = map(Fraction, panel["source_minus_original_relay_interval"][-1])
        assert float(lo) <= difference <= float(hi)
        centre = panel["source_minus_original_relay"][-1]
        radius = Fraction(panel["scalar_rounding_error_upper"])
        assert hi - lo == 2 * radius
        assert abs(difference - centre) <= float(radius) + 1e-15
        assert Fraction(panel["equal_time_flag_variance"]) == variance
        relay[sweep] = difference
    assert relay["16"] > relay["0"] > relay["512"] > 0
    return {
        "flag_mean": float(mean),
        "permanent_covariance_fraction": float(plateau / variance),
        "repaired_minus_original_third_contact": relay,
        "independent_counts": held_native_history(history),
        "illustrative_today_relay_intervals": cosmic_clock_choices(clock),
    }


if __name__ == "__main__":
    print(
        json.dumps(
            {
                "regional_work": uniform_work(),
                "radial_material_work": radial_work(),
                "ACT_history": sky_histories(),
                "native_clock_history": native_history(),
            },
            sort_keys=True,
        )
    )
