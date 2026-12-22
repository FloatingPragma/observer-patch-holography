"""Reduce the paid-source and free-flight records with simultaneous finite-count allowances."""

import argparse
import base64
from hashlib import sha256
import itertools
import json
import math
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
TOL = 3e-10  # covers the probability sampling grid and binary floating arithmetic
BUDGET = 65536
CERT = runpy.run_path(str(HERE / "algebra.py"))["certificate"]


def rad(n):
    return math.sqrt(math.log(2 * BUDGET / 0.01) / (2 * n))


def pm(x, e):
    return [x - e - TOL, x + e + TOL]


def plus(a, b):
    return [a[0] + b[0], a[1] + b[1]]


def minus(a, b):
    return [a[0] - b[1], a[1] - b[0]]


def scale(k, a):
    return sorted([k * a[0], k * a[1]])


def mul(a, b):
    return [min(x * y for x in a for y in b), max(x * y for x in a for y in b)]


def sums(xs):
    out = [0.0, 0.0]
    for x in xs:
        out = plus(out, x)
    return out


def common(a, b):
    return a[0] <= b[1] and b[0] <= a[1]


def clip(a):
    return [max(0, a[0]), min(1, a[1])]


def score(counts, weights, system=0):
    n = sum(counts)
    span = max(weights) - min(weights)
    return pm(
        sum(v * w for v, w in zip(counts, weights, strict=True)) / n,
        span * (rad(n) + system),
    )


def probability(n, h, system=0):
    return clip(pm(h / n, rad(n) + system))


def ordinary_price(data):
    values = []
    for counts in data["one_contact_reference"].values():
        n = sum(counts)
        b, e, o = (probability(n, counts[i]) for i in (0, 2, 3))
        values.append(
            [[math.log(2 * b[0] / p[1]), math.log(2 * b[1] / p[0])] for p in (e, o)]
        )
    joint = [
        [max(q[i][0] for q in values), min(q[i][1] for q in values)] for i in range(2)
    ]
    assert all(p[0] <= p[1] for p in joint)
    return joint


def time_error(timer):
    # Independently measured half appointment. Integer gaps make all the odd-pi
    # aliases equivalent for the contact readout, even if an absolute cycle is lost.
    inv = probability(sum(timer), timer[1])
    return 2 * math.asin(max(abs(1 - 2 * x) for x in inv))


def single(data, k, prices):
    cal = data["calibrations"][str(k)]
    dt = time_error(cal["calibration_half_swap"])
    error = ((k + 1) * dt / 2) ** 2
    report = {}
    for name, case in cal["banks"].items():
        n = case["starts"]
        s, d = (probability(n, x, error) for x in case["crossings"])
        has = clip(minus([1, 1], d))
        one = clip(scale(2, minus(s, d)))
        odd = clip(minus(has, one)) if k % 2 else one
        even = clip(minus(has, odd))
        energy = plus(scale(k, has), odd)
        clock = score(case["energy_clock"], list(range(16)), (2 * (k + 1) * dt) ** 2)
        assert common(energy, clock)
        known = {"blank": 0, "even": k, "odd": k + 1, "sharp": k + 0.5}.get(name)
        if known is not None:
            assert common(clock, [known, known]) and common(energy, [known, known])
        report[name] = dict(
            written=has,
            odd=odd,
            ordinary_passage_energy=energy,
            independent_energy_clock=clock,
        )
        if k == 8:
            report[name]["regional_reference_increment"] = plus(
                mul(prices[0], even), mul(prices[1], odd)
            )
    paid = data["source"]["receipts"]
    n = data["source"]["starts"]
    assert common(report["stopped"]["written"], [paid / n, paid / n])
    assert common(
        report["stopped"]["ordinary_passage_energy"], [(k + 0.5) * paid / n] * 2
    )
    # Directly followed paths and terminal loads have their own enrollment.
    for q, bank in enumerate(cal["joined"]):
        assert sum(bank) == n and bank[2] + bank[3] == paid
        expected = 0.25 if q == 0 else 0.0
        assert common(probability(paid, bank[3], error), [expected] * 2)
        assert common(probability(n - paid, bank[1], error), [1.0, 1.0])
    return dict(timer_odd_pi_error=dt, banks=report)


def pair_probabilities(bank, k, method, system):
    # For a direction-balanced single a successful transit identifies one parity.
    # The two inverse response scores are 2*pass and 1-2*pass, including failure.
    counts = bank[3:]
    if method == "energy":
        intervals = [probability(sum(counts), n, system) for n in counts]
    else:
        weights = [[1, -1], [0, 2]]
        if k % 2:
            weights = weights[::-1]
        intervals = [
            clip(
                score(
                    counts,
                    [
                        weights[i][a] * weights[j][b]
                        for a, b in itertools.product(range(2), repeat=2)
                    ],
                    system,
                )
            )
            for i, j in itertools.product(range(2), repeat=2)
        ]
    assert all(p[0] <= p[1] for p in intervals)
    return intervals


def shannon(box):
    def term(x):
        return -x * math.log(x) if x else 0.0

    parts = []
    for a, b in box:
        vals = [term(a), term(b)]
        if a <= 1 / math.e <= b:
            vals.append(1 / math.e)
        parts.append([min(vals), max(vals)])
    return sums(parts)


def pair(data, k, dt):
    error = ((k + 1) * dt / 2) ** 2
    # Coupling the two erroneous heralds and conditioning on acceptance costs
    # at most 2 errors/(1/4-2 errors); each of two transit reads has error <= error.
    instrument = 2 * error / (0.25 - 2 * error) + 2 * error
    results = {}
    bounds = {}
    for name, modes in data["pair"][str(k)].items():
        for v in modes.values():
            assert sum(v) == data["pair_starts"]
            assert common(probability(sum(v), sum(v[3:]), 2 * error), [0.25, 0.25])
        assert sum(modes["double"][4:]) == 0
        central = pair_probabilities(modes["energy"], k, "energy", instrument)
        indirect = pair_probabilities(modes["single"], k, "single", instrument)
        assert all(common(p, q) for p, q in zip(central, indirect, strict=True))
        bounds[name] = indirect
        results[name] = dict(from_ordinary_passages=indirect, direct_parity=central)
    estimates = {}
    for name in ("dense", "sparse"):
        ref = bounds[name]
        odds = [
            0.5 * math.log(ref[0][0] * ref[3][0] / (ref[1][1] * ref[2][1])),
            0.5 * math.log(ref[0][1] * ref[3][1] / (ref[1][0] * ref[2][0])),
        ]
        prices = [[-math.log(b), -math.log(a)] for a, b in ref]
        charge = sums(
            mul(minus(b, a), c)
            for a, b, c in zip(bounds["same"], bounds["opposite"], prices, strict=True)
        )
        estimates[name] = dict(
            reference_log_odds_half=odds, measured_modular_difference=charge
        )
    assert estimates["sparse"]["measured_modular_difference"][0] > 0
    assert common(estimates["dense"]["measured_modular_difference"], [0, 0])
    secants = {}
    for den in (8, 32):
        h = scale(
            den,
            minus(
                shannon(bounds[f"opposite_mix_{den}"]),
                shannon(bounds[f"same_mix_{den}"]),
            ),
        )
        assert h[0] > 0
        secants[str(den)] = h
    return dict(
        sectors=results,
        references=estimates,
        measured_entropy_secants=secants,
        detector_total_variation_allowance=instrument,
    )


def flights(data, pairs, calibrations):
    out = {}
    for setting, panel in data["flight"].items():
        _, k = setting.split("/")
        dt = calibrations[k]["timer_odd_pi_error"]
        M = panel["geometry"]
        ranges = pairs[k]["sectors"]
        herald = pairs[k]["detector_total_variation_allowance"]
        result = {}
        tested = 0
        for q, banks in panel["probes"].items():
            series = []
            for i, t in enumerate(data["times"]):
                # An actual once-calibrated board clock fixes the first cycle for free flight.
                # In a sharp initial coin and port, the energy standard deviation is < 5
                # from at most six half-hops and one marked off-diagonal element <= 9/2.
                sys = 5 * t * dt / math.pi + herald

                def hist(name):
                    full = banks[name][i]
                    assert sum(full) == panel["starts"]
                    assert name == "blank" or common(
                        probability(sum(full), sum(full[3:]), herald), [0.25, 0.25]
                    )
                    return full if name == "blank" else full[3:]

                basis = [hist("basis_" + str(j)) for j in range(4)]
                for name in ("dense", "sparse", "same", "opposite"):
                    actual = hist(name)
                    for b, h in enumerate(actual):
                        probs = [probability(sum(z), z[b], sys) for z in basis]
                        expect = sums(
                            mul(x, y)
                            for x, y in zip(
                                ranges[name]["from_ordinary_passages"],
                                probs,
                                strict=True,
                            )
                        )
                        assert common(expect, probability(sum(actual), h, sys)), (
                            setting,
                            q,
                            t,
                            name,
                            b,
                        )
                        tested += 1
                hist("blank")

                def endpoints(name):
                    v = hist(name)
                    return [
                        probability(sum(v), v[-1], sys),
                        probability(sum(v), v[-1] + v[M["far_owner"]], sys),
                    ]

                a, b = endpoints("same"), endpoints("opposite")
                differences = [minus(y, x) for x, y in zip(a, b, strict=True)]
                if q == "2":
                    assert all(common(x, [0, 0]) for x in differences)
                if q == "1" and t == 4 and k == "8":
                    assert max(v[1] for v in differences) < 0
                series.append(
                    dict(
                        appointment=t,
                        far_port_contrast=differences[0],
                        away_owner_contrast=differences[1],
                        same=safe_rate(hist("same")),
                        opposite=safe_rate(hist("opposite")),
                    )
                )
            result[q] = series
        out[setting] = dict(geometry=M, checked_prediction_bins=tested, readings=result)
    return out


def safe_rate(v):
    return dict(admissions=sum(v), far_port=v[-1], rate=v[-1] / sum(v))


def ordinary_control(data, dt):
    obs = data["ordinary_energy"]
    intervals = []
    for old, new in obs["old_and_new_contact_banks"]:
        prices = obs["phase_bins"]
        sys = (max(prices) * dt / 2) ** 2
        intervals.append(minus(score(new, prices, sys), score(old, prices, sys)))
    e = plus([obs["added_private_reference_energy"]] * 2, sums(intervals))
    assert common(e, [obs["exact_added_energy"]] * 2) and e[0] > 0
    result = []
    for i, t in enumerate(data["times"]):
        readings = {}
        for region in data["panels"]["probe"][i]:
            values = {}
            for group, N in (("probe", 1), ("source", 1), ("both", 2)):
                c = data["panels"][group][i][region]
                assert sum(c) == data["starts"]
                bound = 1 if region in ("launch", "far_port") else N
                # The read is a projection for a single port. For an owner it is
                # bounded by N. Normalize its expectation to a binary POVM.
                p = clip(
                    pm(
                        sum(j * n for j, n in enumerate(c)) / sum(c) / bound,
                        rad(sum(c)) + 3e-8,
                    )
                )
                angle = t * dt / math.pi * math.sqrt(1.5 * N)
                values[group] = scale(
                    bound,
                    [
                        math.sin(max(0, math.asin(math.sqrt(p[0])) - angle)) ** 2,
                        math.sin(min(math.pi / 2, math.asin(math.sqrt(p[1])) + angle))
                        ** 2,
                    ],
                )
            readings[region] = minus(
                minus(values["both"], values["source"]), values["probe"]
            )
        result.append(readings)
    assert result[-1]["launch"][0] > 0
    return dict(
        added_ordinary_energy=e, exposures=data["times"], interaction_contrast=result
    )


def reduce(data):
    if (HERE.parent.parent / "maps.json").is_file():
        release = HERE.parents[2]
        model = next(p for p in HERE.parents if p.name == "model")
        reference = (
            model
            / "experiments/interval_echo_shell_flux/product_address/green_response"
            / "material_recoil/overlap_source/native_boundary/stock/aperture/source_reader.json"
        )
        transport = release / "transport.json"
    else:
        reference = HERE.parent / "data/source_reader.json"
        transport = HERE.parent / "data/release_transport.json"
    assert (
        sha256(transport.read_bytes()).hexdigest() == data["ordinary_pair_input_sha256"]
    )
    raw = reference.read_bytes()
    assert sha256(raw).hexdigest() == data["ordinary_one_contact_reference_sha256"]
    cases = json.loads(raw)["cases"]
    assert data["one_contact_reference"] == {
        arm: cases[arm]["records"]["reference"] for arm in ("8_A", "8_B")
    }
    for k in (7, 8):
        CERT(k)
    f = data["source"]
    bits = base64.b64decode(f["flags_little_endian"], validate=True)
    assert (
        len(bits) * 8 == f["starts"]
        and sum(b.bit_count() for b in bits) == f["receipts"]
    )
    prices = ordinary_price(data)
    cal = {str(k): single(data, k, prices) for k in (7, 8)}
    pairs = {k: pair(data, int(k), z["timer_odd_pi_error"]) for k, z in cal.items()}
    sparse = pairs["8"]["references"]["sparse"]["measured_modular_difference"]
    ideal = math.log(307 / 205)
    assert sparse[0] <= ideal <= sparse[1]
    return dict(
        confidence_at_least=0.99,
        finite_scalar_tests_budget=BUDGET,
        source=dict(
            starts=f["starts"],
            receipts=f["receipts"],
            appointments=f["appointments"],
            original_payment_probability=probability(f["starts"], f["receipts"]),
        ),
        ordinary_modular_prices=prices,
        one_contact=cal,
        two_contacts=pairs,
        double_only_stationarity=dict(
            ideal_tangent_difference=ideal,
            ideal_minimum_maximum_residual=ideal / 2,
            measured_minimum_maximum_residual=sparse[0] / 2,
        ),
        free_flight=flights(data, pairs, cal),
        ordinary_addition=ordinary_control(
            json.loads((HERE / "ordinary.json").read_bytes()),
            cal["8"]["timer_odd_pi_error"],
        ),
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--write", action="store_true")
    args = cli.parse_args()
    result = reduce(json.loads((HERE / "records.json").read_bytes()))
    path = HERE / "analysis.json"
    if args.write:
        path.write_text(json.dumps(result, indent=1, allow_nan=False) + "\n")
    else:
        assert result == json.loads(path.read_bytes())
    print("Original source", result["source"])
    print("Energy", result["one_contact"]["8"]["banks"]["stopped"])
    print(
        "Two-contact source",
        result["two_contacts"]["8"]["references"],
        result["two_contacts"]["8"]["measured_entropy_secants"],
    )
    added = result["ordinary_addition"]
    print(
        "Added ordinary energy",
        added["added_ordinary_energy"],
        "launch occupancy interaction at time 8",
        added["interaction_contrast"][-1]["launch"],
    )
    for name, v in result["free_flight"].items():
        print(
            name,
            v["checked_prediction_bins"],
            [v["readings"][q][3]["far_port_contrast"] for q in ("1", "2")],
        )
