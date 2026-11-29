"""Infer a prepared overlap population from independent local and exterior records."""

import argparse
from fractions import Fraction as Q
from hashlib import sha256
from itertools import product
import json
from math import log, sqrt
from pathlib import Path

import numpy as np

from . import material, ruler

HERE = Path(__file__).resolve().parent
N = 2**36
LOW, HIGH = 240, 720
HELD = (0, 32, 480)
FAMILY = 5 * material.CHAINS * (2 + 4 + 1 + len(HELD)) + 2
ERR = sqrt(log(2 * FAMILY / 0.01) / (2 * N)) + 1e-12


def interval(p, error=ERR):
    return [p - error, p + error]


def linear(weights, intervals):
    endpoints = [
        sorted((w * lo, w * hi)) for w, (lo, hi) in zip(weights, intervals, strict=True)
    ]
    # Extra outward slack exceeds binary64 rounding for all reported inputs.
    return [sum(x[0] for x in endpoints) - 1e-13, sum(x[1] for x in endpoints) + 1e-13]


def population(b, calibration):
    original, repaired = calibration
    if original[0] <= repaired[1]:
        raise ValueError("The endpoint susceptibilities are indistinguishable")
    corners = [(x - y) / (x - z) for x, y, z in product(original, b, repaired)]
    return [min(corners) - 1e-12, max(corners) + 1e-12]


def dose_decoder(counts, calibration):
    left, right = [[interval(c / N) for c in samples] for samples in counts]
    factor = 4 * material.VOLUME / (HIGH - LOW)
    slopes = [linear([-factor, factor], pair) for pair in zip(left, right, strict=True)]
    forecast = {}
    for d in HELD:
        alpha = (d - LOW) / (HIGH - LOW)
        forecast[d] = [
            linear([1 - alpha, alpha], pair) for pair in zip(left, right, strict=True)
        ]
    return [population(b, calibration) for b in slopes], forecast


def local_decoder(heads, coincidences, reference, calibrated):
    t, u = reference
    score = np.array([-log(float(x)) for x in t])
    score -= (max(score) + min(score)) / 2  # all distributions have unit sum
    gain = sum(float(y - x) * k for x, y, k in zip(t, u, score, strict=True))
    assert gain > 0
    a, b = calibrated["original"][:2]
    A, B = calibrated["source"][:2]
    p0 = float(a + b / 4)
    change = float(A + B / 4 - a - b / 4)
    fractions, rates, charges = [], [], []
    for cells, h in zip(heads, coincidences, strict=True):
        value = sum(
            (c / N - float(x)) * k for c, x, k in zip(cells, t, score, strict=True)
        )
        charge = interval(value, ERR * sum(abs(x) for x in score) + 1e-13)
        fraction = [q / gain for q in charge]
        bounds = linear((change, 0.25), (fraction, interval(h / N)))
        fractions.append(fraction)
        rates.append([p0 + v for v in bounds])
        charges.append(charge)
    return gain, charges, fractions, rates


def overlaps(left, right):
    return max(left[0], right[0]) <= min(left[1], right[1])


def bernoulli(rng, rates):
    return [int(rng.binomial(N, float(v))) for v in rates]


def source_inputs(moments, reference, stats, seed):
    """Local detector runs on disjoint fresh copies. Decoder sees only the counts."""
    rng = np.random.default_rng(seed)
    base, partial, fractions = moments
    ordinary, repaired = stats["original"], stats["source"]
    t, u = reference
    contacts, heads, pairs = [], [], []
    for d in (LOW, HIGH):
        contacts.append(
            bernoulli(
                rng,
                [
                    p + b * d / (4 * material.VOLUME)
                    for p, b in zip(base, partial, strict=True)
                ],
            )
        )
    for p, b, f in zip(base, partial, fractions, strict=True):
        desired = [(1 - f) * x + f * y for x, y in zip(t, u, strict=True)]
        heads.append(rng.multinomial(N, np.array(desired, float)).tolist())
        a = (1 - f) * ordinary[0] + f * repaired[0]
        h = 4 * (p - a) - b
        assert 0 <= h <= b
        pairs.extend(bernoulli(rng, [h]))
    return dict(
        seed=seed, pass_counts=contacts, four_head_counts=heads, target_partial=pairs
    )


def covariance_check(stocks, moments, stats):
    sync = stocks["same_appointment"][0]
    x, b, f = moments["same_appointment"]
    y, b_control, f_control = moments["separate_appointments"]
    assert b == b_control and f == f_control
    B = stats["source"][1] - stats["original"][1]
    delta_n = stats["source"][2] - stats["original"][2]
    diffs = []
    for i in range(material.CHAINS):
        cov = sum(
            sum(weight * bits[i] * bits[j] for bits, weight in sync.items())
            - f[i] * f[j]
            for j in range(material.CHAINS)
            if j != i
        )
        exact = cov * B * delta_n / (4 * material.VOLUME)
        assert exact == x[i] - y[i]
        diffs.append(str(exact))
    return diffs


def run():
    material.source.check_gate()
    archive, stocks = material.masks_and_stocks()
    paths, whole, transmitting = ruler.topology(archive)
    legs = sum(sum(len(mask) for mask, _ in options) for _, _, options in paths)
    total_legs = legs * len(stocks) * len(HELD)
    reference = material.head_reference()
    stats = material.source.records()[2]
    rng = np.random.default_rng(77031)
    calibration_counts = bernoulli(rng, [stats[k][1] for k in ("original", "source")])
    calibration = [interval(k / N) for k in calibration_counts]
    moments = {k: material.source_moments(s) for k, s in stocks.items()}
    arms = {}
    for n, (name, stock) in enumerate(stocks.items()):
        base, partial, fractions = moments[name]
        inputs = source_inputs(moments[name], reference, stats, 78031 + n)
        dose_f, forecasts = dose_decoder(inputs["pass_counts"], calibration)
        gain, charge, head_f, local = local_decoder(
            inputs["four_head_counts"], inputs["target_partial"], reference, stats
        )
        for truth, f1, f2 in zip(fractions, dose_f, head_f, strict=True):
            assert overlaps(f1, (float(truth),) * 2) and overlaps(
                f2, (float(truth),) * 2
            )
        local_tide = ruler.predict(paths, local)
        held = {}
        for j, d in enumerate(HELD):
            rates = [
                p + b * d / (4 * material.VOLUME)
                for p, b in zip(base, partial, strict=True)
            ]
            assert all(0 < r <= Q(1, 2) for r in rates)
            forecast = ruler.predict(paths, forecasts[d])
            seed = 79031 + 3 * n + j
            counts = bernoulli(np.random.default_rng(seed), rates)
            predicted = forecasts[d]
            assert all(
                overlaps(interval(y / N), x)
                for x, y in zip(predicted, counts, strict=True)
            )
            receiver = ruler.observe(paths, rates, 80031 + 3 * n + j, total_legs)
            exact = ruler.exact_tide(paths, rates)
            observed = receiver["release_interval"]
            assert overlaps(forecast, observed) and overlaps(
                observed, (float(exact),) * 2
            )
            if d == 0:
                assert overlaps(local_tide, observed)
                assert all(
                    overlaps(x, interval(k / N))
                    for x, k in zip(local, counts, strict=True)
                )
            direct = material.direct_counts(stock, d, 81031 + 3 * n + j)
            for k, m, truth in zip(
                direct["passes"], direct["failures"], rates, strict=True
            ):
                trials = k + m
                err = sqrt(
                    log(2 * len(stocks) * len(HELD) * material.CHAINS / 0.01)
                    / (2 * trials)
                )
                assert abs(k / trials - float(truth)) <= err
            held[str(d)] = dict(
                exact_rates=list(map(str, rates)),
                exact_release=str(exact),
                input_forecast=forecast,
                rate_forecasts=predicted,
                pass_counts=counts,
                gate_seed=seed,
                held_receiver=receiver,
                direct_tickets=direct,
            )
        arms[name] = dict(
            inputs=inputs,
            exact_repaired_fractions=list(map(str, fractions)),
            dose_fractions=dose_f,
            head_fractions=head_f,
            modular_nats=charge,
            two_local_readers_zero_forecast=local_tide,
            held=held,
        )

    def exact(name, d):
        return Q(arms[name]["held"][str(d)]["exact_release"])

    for name, archived in (
        ("unloaded", "original"),
        ("repaired", "all"),
        ("ordinary_match", "ordinary_equivalent"),
    ):
        assert exact(name, 0) == Q(archive["preparations"][archived]["tide"])
    assert moments["repaired"][0] == moments["ordinary_match"][0]
    assert all(
        max(b) < min(a)
        for a, b in zip(
            arms["repaired"]["dose_fractions"],
            arms["ordinary_match"]["dose_fractions"],
            strict=True,
        )
    )
    resolved = {}
    for d in HELD:
        rep = arms["repaired"]["held"][str(d)]["held_receiver"]["release_interval"]
        ord_ = arms["ordinary_match"]["held"][str(d)]["held_receiver"][
            "release_interval"
        ]
        resolved[str(d)] = not overlaps(rep, ord_)
    control = ruler.unrestricted(paths, whole, 2)
    assert Q(control["release"]) == Q(
        archive["preparations"]["original"]["unrestricted_tide"]
    )
    sources = {
        p.name: sha256(p.read_bytes()).hexdigest()
        for p in (material.RELAY_RECORD, material.CLOCK_RECORD, HERE / "DESIGN.md")
    }
    return dict(
        inputs_sha256=sources,
        local_shots=N,
        confidence_per_named_family=0.99,
        local_comparisons=FAMILY,
        local_epsilon=ERR,
        exterior_route_legs=total_legs,
        calibration_seed=77031,
        partial_head_calibration=calibration_counts,
        ordinary_challenge=[LOW, HIGH],
        measured_additions=list(HELD),
        two_head_reference=[list(map(str, v)) for v in reference],
        one_repaired_modular_increment_nats=gain,
        ordinary_equivalent_singles=str(stocks["ordinary_match"][1]),
        repaired_vs_matched_exterior_resolved=resolved,
        shared_address_covariance_rate_difference=covariance_check(
            stocks, moments, stats
        ),
        transmitting_sources=transmitting,
        unrestricted=control,
        arms=arms,
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--write", action="store_true", help="replace the measured receipt"
    )
    args = parser.parse_args()
    receipt = run()
    path = HERE / "records.json"
    if args.write:
        path.write_text(json.dumps(receipt, indent=2, allow_nan=False) + "\n")
    elif json.loads(path.read_text()) != receipt:
        raise ValueError("Replay differs from the deposited receipt")
    for name, arm in receipt["arms"].items():
        print(name, [float(Q(row["exact_release"])) for row in arm["held"].values()])


if __name__ == "__main__":
    main()
