"""Native exterior pulse for bulk modular scores and the ordinary calibration test."""

import argparse
from fractions import Fraction as Q
from itertools import product
import json
import math
import numpy as np
from count_bounds import interval

from relay import (
    ALPHA,
    ALL_LINES,
    HERE,
    NATIVE_EDGES,
    TAG,
    calibration,
    histories,
    law,
    spectra,
    stock_at,
    tag_certificate,
)

STEP = Q(1, 32)
NCAL = 2**43
PILOT = 2**40
N = 2**49
SEED = 261129264
FAMILIES = ("same_admixture", "opposite_admixtures")


def ci(k, n):
    return interval(k, n, ALPHA)


def law_tables(paths, variations, routes):
    outcome = []
    for i, (path, lines) in enumerate(zip(paths, ALL_LINES)):
        stock = stock_at(i, variations)
        partial = []
        for j, line in enumerate(lines):
            x = histories(path, stock, line)
            expected = routes[i, j] * (1 - law.probability(stock, line))
            assert abs(x[1::2].sum() - expected) < 2e-14 and abs(x.sum() - 1) < 2e-14
            partial.append(x)
        outcome.append(np.array(partial))
    return outcome


def bank_table(ideal, tapes, weights, stock_probs, k, cals, baseline, arrays, key):
    flat = np.concatenate(
        [(w[:, None] * events).ravel() for w, events in zip(weights, tapes)]
    )
    raw = ideal.multinomial(N, flat / flat.sum())
    arrays[key] = raw
    count = int(raw[1::2].sum())
    exact = flat[1::2].sum()
    assert ci(count, N)[0] <= exact <= ci(count, N)[1]
    return dict(
        total=N,
        received=count,
        measured=count / N,
        exact=exact,
        bounds=ci(count, N),
        entropy=-np.sum(stock_probs * np.log(stock_probs)),
        ordinary_score=np.sum(stock_probs * k),
        score_with_actual_coefficients=np.sum(stock_probs * cals),
        relative_entropy=np.sum(stock_probs * np.log(stock_probs / baseline)),
    )


def clock_geometry(variations):
    # All AB distances come directly from unchanged fresh stock pairs.
    from first_variation import scalar_geometry

    stocks = [stock_at(i, variations) for i in range(12)]
    lengths = {
        e: 1 / (1 - law.probability(stocks[e[0]], stocks[e[1]])) for e in NATIVE_EDGES
    }
    return dict(
        range_min=min(lengths.values()),
        range_max=max(lengths.values()),
        area_volume=scalar_geometry(lengths).tolist(),
    )


def matter_source(rng, site, family):
    # Spectral work candidates use each actual incident signed native Hamiltonian.
    ops = []
    for a, b in NATIVE_EDGES:
        if site in (a, b):
            gamma, delta = law.cell_seam_terms((a, b))
            h = 1j * math.sqrt(2) * gamma + 2 * delta
            assert np.max(abs(h + h.T)) < 1e-14
            eig, v = np.linalg.eigh(h)
            ops.append(((a, b), eig, v))
    results = {}
    for t in (-STEP, STEP):
        stock = stock_at(site, {site: (family, t)})
        rows = []
        for e, val, vec in ops:
            p = np.diag(vec.conj().T @ stock @ vec).real
            raw = rng.multinomial(PILOT, p / p.sum())
            exact = p @ val
            assert abs(exact) < 3e-14
            measured = raw @ val / PILOT
            # A bounded signed energy sum, no Gaussian or independent-bin assumption.
            width = (val.max() - val.min()) * math.sqrt(
                math.log(2 / ALPHA) / (2 * PILOT)
            )
            assert abs(measured - exact) <= width
            rows.append(
                dict(
                    edge=e,
                    eigenvalues=val.tolist(),
                    stored_counts=raw.tolist(),
                    exact_mean=exact,
                    measured_mean=measured,
                    mean_99_halfwidth=width,
                    absolute_mean=p @ abs(val),
                )
            )
        results[str(t)] = rows
    return results


def tagging(rng, paths, ref, configs, actual_gains):
    out = []
    for owner, path in enumerate(paths):
        rows = []
        for i, line in enumerate(ALL_LINES[owner]):
            # Address/line measurements are allocated independently of the stock.
            # Four tag successes per internal receiver are needed to guarantee
            # both self copies, the cross copy, and the outgoing prepared copy.
            h = Q(1, 128) ** (4 * (len(path) - 1))
            accepted_target = 2**20
            offered = accepted_target * h.denominator
            batches, rem = divmod(offered, 2**60)
            batch_sizes = np.full(batches + (rem > 0), 2**60, dtype=np.int64)
            if rem:
                batch_sizes[-1] = rem
            # Each four-tag filter has probability 2^-28, representable together
            # with its complement in binary64. Sequential binomial thinning
            # avoids cancellation of 1-2^-56 in a rare-event RNG.
            survivors = batch_sizes
            for _ in path[1:]:
                survivors = rng.binomial(survivors, TAG**4)
            accepted = int(survivors.sum())
            chance = actual_gains[owner, i] * (1 - ref[owner, i])
            received = int(rng.binomial(accepted, chance))
            assert ci(received, accepted)[0] <= chance <= ci(received, accepted)[1]
            rows.append(
                dict(
                    offered=str(offered),
                    enrolled=accepted,
                    unmatched=str(offered - accepted),
                    received=received,
                    pulse_rate_on_enrolled=received / accepted,
                    expected_pulse=chance,
                    exact_probability_enrolled=str(h),
                )
            )
        out.append(rows)
    full = tag_certificate(paths, configs)
    # Enumerate all independently tagged AA/BB/AB samples at one actual cross.
    # The sender stock can be arbitrary. A shared label across the receiver's
    # self-bank pair would produce a different result.
    probe = ALL_LINES[1][0]
    sigma = stock_at(0, {})
    residual = (sigma - TAG * probe) / (1 - TAG)
    stocks = (residual, probe)
    sender = stock_at(1, {1: (FAMILIES[0], STEP)})
    aa = (1 - law.probability(sender, sender)) / 2
    qmix = np.zeros(8)
    shares = np.zeros(8)
    for tags in product((0, 1), repeat=3):
        prob = math.prod(TAG if tag else 1 - TAG for tag in tags)
        k, receiver, m = tags
        bb = (1 - law.probability(stocks[k], stocks[receiver])) / 2
        ab = (1 - law.probability(sender, stocks[m])) / 2
        for h, bits in enumerate(product((0, 1), repeat=3)):
            qmix[h] += prob * math.prod(
                p if bit else 1 - p for p, bit in zip((aa, bb, ab), bits)
            )
    from transmission import probabilities

    for i, v in enumerate(stocks):
        shares += (TAG if i else 1 - TAG) * probabilities(sender, v)[1]
    np.testing.assert_allclose(
        qmix, probabilities(sender, sigma)[1], atol=3e-15, rtol=0
    )
    assert abs(shares - qmix).sum() > 0.001
    return dict(
        ports=out,
        positive_remainders=full,
        crossed_raw_sign_max_error=float(
            max(abs(qmix - probabilities(sender, sigma)[1]))
        ),
        shared_label_raw_total_variation=np.abs(shares - qmix).sum() / 2,
    )


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--write", action="store_true")
    opt = ap.parse_args()
    rng = np.random.default_rng(SEED)
    paths, ghat, gl, gu, cal = calibration(rng, NCAL)
    true_g = np.array(
        [[line["gain"] for line in panel] for panel in cal["ordinary_lines"]]
    )
    ref = spectra({})
    count = rng.multinomial(PILOT, ref[0] / ref[0].sum())
    k = -np.log(ref[0])
    khat = -np.log(count / PILOT)
    kb = np.array([[-math.log(z) for z in reversed(ci(int(n), PILOT))] for n in count])
    rates = khat[None, :] / ghat
    z = rates.sum()
    weights = rates / z
    coeff_true = rates * true_g
    errors = np.maximum(abs(rates * gl - kb[:, 1]), abs(rates * gu - kb[:, 0]))
    arrays = {}

    def acquire(var, name):
        ps = spectra(var)
        recorded = bank_table(
            rng,
            law_tables(paths, var, true_g),
            weights,
            ps,
            k,
            coeff_true,
            ref,
            arrays,
            name,
        )
        assert (
            abs(z * recorded["exact"] - (coeff_true.sum() - np.sum(coeff_true * ps)))
            < 1e-10
        )
        return recorded, ps

    reference, _ = acquire({}, "ordinary_reference")
    geometry = clock_geometry({})
    area = geometry["area_volume"][0]
    kappa = area / reference["measured"]
    eta = z / kappa
    tests = {}
    patterns = []
    for i in range(12):
        for family in FAMILIES:
            patterns.append((f"port_{i}_{family}", [i], family))
    # Non-adjacent 0 and 3 have no shared interior link, so the combined AB
    # geometry also preserves the reference exactly.
    patterns.append(("opposite_ports_0_and_3", [0, 3], FAMILIES[0]))
    for name, sites, family in patterns:
        arms = {}
        probs = {}
        for t in (-STEP, STEP):
            var = {i: (family, t) for i in sites}
            geom = clock_geometry(var)
            assert (
                abs(geom["range_min"] - 192 / 161) < 1e-13
                and abs(geom["range_max"] - 192 / 161) < 1e-13
            )
            panel, ps = acquire(var, name + ("_lo" if t < 0 else "_hi"))
            panel["ab_clock_range"] = geom["area_volume"]
            arms[str(t)] = panel
            probs[str(t)] = ps
        plus, minus = arms[str(STEP)], arms[str(-STEP)]
        span = 2 * float(STEP)
        expected = (plus["ordinary_score"] - minus["ordinary_score"]) / span
        estimate = -z * (plus["measured"] - minus["measured"]) / span
        calibration_error = (
            np.sum(errors * np.abs(probs[str(STEP)] - probs[str(-STEP)])) / span
        )
        # A second conservative bound avoids using any exact held probabilities.
        independent_error = sum(2 * np.max(errors[i]) for i in sites) / span
        ci_x = [
            -z * (plus["bounds"][1 - i] - minus["bounds"][i]) / span
            + (-1 if i == 0 else 1) * independent_error
            for i in (0, 1)
        ]
        assert ci_x[0] < expected < ci_x[1]
        for direction in (plus, minus):
            finite = (
                direction["entropy"]
                - reference["entropy"]
                + z * (direction["exact"] - reference["exact"])
            )
            delta = abs(finite + direction["relative_entropy"])
            assert delta < independent_error * span + 1e-12
            direction["finite_ceiling_residual"] = finite
        tests[name] = dict(
            arms=arms,
            expected_modular_secant=expected,
            measured_modular_secant=estimate,
            count_and_ordinary_calibration_99=ci_x,
            fitted_price=False,
            area_secant=kappa * (plus["measured"] - minus["measured"]) / span,
            ordinary_error_with_external_frequency_bound=independent_error,
            observed_direction_error_bound=calibration_error,
        )
    older = json.loads(
        (HERE.parent / "boundary_transmission/weighted-pulses.json").read_bytes()
    )
    past = older["experiments"]["ordinary_modular"]
    exact_eta = 12 * (np.sum(k) - np.dot(ref[0], k)) / area
    old_ideal = 3 * (np.sum(k) - np.dot(ref[0], k)) / area
    assert abs(eta - exact_eta) < 0.002
    tags = tagging(
        rng, paths, ref, {i: (FAMILIES[0], -STEP) for i in range(12)}, true_g
    )
    rows = {str(i): {f: matter_source(rng, i, f) for f in FAMILIES} for i in range(12)}
    data = dict(
        seed=SEED,
        full_joint_trials=N,
        archive=cal,
        chosen_paths=paths,
        ordinary_reference=reference,
        spectral_reference_counts=count.tolist(),
        pilot_trials=PILOT,
        ideal_reference_six=ref[0].tolist(),
        price_on_ordinary_shell=eta,
        ordinary_area_per_terminal_pulse=kappa,
        ordinary_inverse_gain_sum=z,
        ideal_all_twelve_price=exact_eta,
        ideal_three_gateway_price=old_ideal,
        earlier_three_gateway_measured_price=past["reference_only_price_nats_per_area"],
        same_reference_area_and_capability_ratio=exact_eta / old_ideal,
        cross_clock_geometry=geometry,
        held_tests=tests,
        tagged_stocks=tags,
        signed_generator=rows,
    )
    target = HERE / "bulk-pulses.json"
    history = HERE / "word-counts.npz"
    if opt.write:
        target.write_text(json.dumps(data, indent=2, allow_nan=False) + "\n")
        np.savez_compressed(history, **arrays)
    else:
        assert json.loads(target.read_bytes()) == json.loads(json.dumps(data))
        with np.load(history) as stored:
            assert set(stored.files) == set(arrays)
            for key, record in arrays.items():
                np.testing.assert_array_equal(stored[key], record)
    print(
        "whole-shell price",
        eta,
        "old",
        past["reference_only_price_nats_per_area"],
        "Z",
        z,
    )
    for a in (
        "port_1_same_admixture",
        "port_4_same_admixture",
        "port_4_opposite_admixtures",
        "opposite_ports_0_and_3",
    ):
        v = tests[a]
        print(
            a,
            v["measured_modular_secant"],
            v["count_and_ordinary_calibration_99"],
            v["expected_modular_secant"],
        )
    print(
        "geometry",
        geometry,
        "full tagged-stock minimum",
        tags["positive_remainders"]["mixed_remainder_min_eigenvalue"],
    )


if __name__ == "__main__":
    main()
