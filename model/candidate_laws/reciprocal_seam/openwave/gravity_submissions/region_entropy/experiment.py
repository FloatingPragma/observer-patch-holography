"""Bound the entropy of the stationary six-owner region from calibrated mixtures."""

import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
from mpmath import iv
import sympy as sp

from ...row_26.tagged_mass_response.released_source import central_variance, release

HERE = Path(__file__).resolve().parent
SOURCE = HERE.parents[1] / "row_26/tagged_mass_response"
SELECTORS = SOURCE / "strain_identification/result.json"
PIN = "c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac"


def require(test, message):
    if not test:
        raise ValueError(message)


def interval(q):
    q = sp.Rational(q)
    return iv.mpf(int(q.p)) / int(q.q)


def evaluate(coefficients, argument):
    value = iv.mpf(0)
    for coefficient in coefficients:
        value = value * argument + interval(coefficient)
    return value


def enclosure(value, digits=9):
    # Produce outward decimal rational endpoints, checked against the interval.
    scale = 10**digits
    lower = int(float(value.a) * scale) - 2
    upper = int(float(value.b) * scale) + 2
    require(
        interval(sp.Rational(lower, scale))
        <= value
        <= interval(sp.Rational(upper, scale)),
        "outward reporting bound",
    )
    return [lower / scale, upper / scale]


def preparations(swaps, receipt):
    inputs = [sp.zeros(30), sp.zeros(30)]
    for item in receipt["signed_selector"]:
        setting = item["setting"]
        quota = sp.Rational(item["quota"])
        ket = sp.zeros(30, 1)
        if isinstance(setting, int):
            ket[setting] = 1
        else:
            edge, i, j, sign = setting
            require(
                i != j and swaps[edge][j, i] == 1 and sign in (-1, 1),
                "parity preparation",
            )
            ket[i], ket[j] = 1, sign
        inputs[1 if quota < 0 else 0] += abs(quota) * ket * ket.T / ket.dot(ket)
    require(
        all(matrix.trace() == 1 for matrix in inputs), "normalized source preparations"
    )
    return inputs


def populations(action, inputs):
    poly = action.charpoly().as_poly()
    ranges = poly.intervals(eps=sp.Rational(1, 10**85))
    require(
        len(ranges) == 30 and all(m == 1 for _, m in ranges), "simple real spectrum"
    )
    coeff = poly.all_coeffs()
    # Cayley-Hamilton gives these coefficients for adj(zI-M). At a simple
    # eigenvalue z, adj(zI-M)/p'(z) is exactly its spectral projection.
    adj = sp.eye(30)
    sparse = [list(a.todok().items()) for a in inputs]
    numerators = [[], []]
    for k in range(30):
        for row, entries in zip(numerators, sparse):
            row.append(sum(value * adj[j, i] for (i, j), value in entries))
        if k + 1 < 30:
            adj = action * adj + coeff[k + 1] * sp.eye(30)
    probabilities = [[], []]
    for (left, right), _ in ranges:
        root = iv.mpf([interval(left).a, interval(right).b])
        slope = evaluate(poly.diff().all_coeffs(), root)
        for out, num in zip(probabilities, numerators):
            probability = evaluate(num, root) / slope
            require(probability > 0 and probability < 1, "strictly positive population")
            out.append(probability)
    return probabilities


def receiver_check(words, owners, edges, H, inputs, weight, energy):
    fixture = json.loads(
        (HERE.parents[1] / "row_27/tagged_clock_survey/source.json").read_bytes()
    )
    require(fixture["manifest_sha256"] == PIN, "receiver pin")
    decoder, per_word = central_variance.instrument(words, owners, edges, fixture)
    bins = sorted(decoder)
    bin_matrix = np.array([[signal == b for signal in per_word] for b in bins], float)
    scores = np.array([decoder[b] / 18 for b in bins])
    _, vectors = np.linalg.eigh(np.array(H, float))
    components = [np.diag(vectors.T @ np.array(a, float) @ vectors) for a in inputs]
    p_plus, p_minus = [bin_matrix @ ((vectors**2) @ q) for q in components]
    require(
        abs(scores @ (p_plus - p_minus) - float(energy)) < 1e-12,
        "exterior score identity",
    )
    p_mixed = p_minus + float(weight) * (p_plus - p_minus)
    n = 2**25
    seed = 20261209278
    rng = np.random.default_rng(seed)
    counts = [rng.multinomial(n, p / p.sum()).tolist() for p in [p_mixed, p_minus]]
    measured = sum(
        interval(sp.Rational((a - b) * decoder[f], 18 * n))
        for (a, b), f in zip(zip(*counts), bins)
    )
    # Include a per-arm trace-distance allowance for both registered operations.
    prep = iv.sqrt(30) * interval(sp.Rational(1, 10**8)) + interval(
        sp.Rational(15, 2**32)
    )
    width = interval(sp.Rational(max(decoder.values()) - min(decoder.values()), 18))
    radius = width * (iv.sqrt(iv.ln(200) / n) + 2 * prep)
    expected = interval(weight * energy)
    require(
        measured - radius > 0 and measured - radius < expected < measured + radius,
        "mixed source weighing",
    )
    entropy_error = prep * iv.ln(29) - prep * iv.ln(prep) - (1 - prep) * iv.ln(1 - prep)
    return dict(
        plus_weight=str(weight),
        seed=seed,
        draws_per_arm=n,
        bins=[str(f) for f in bins],
        squared_flux_scores=[decoder[b] for b in bins],
        mixed_and_minus_counts=counts,
        measured=enclosure(measured),
        interval_99=[enclosure(measured - radius)[0], enclosure(measured + radius)[1]],
        single_preparation_entropy_error_bound_nats=enclosure(entropy_error)[1],
    )


def run(archive=None):
    if not __debug__:
        raise RuntimeError("The enrolled instrument checks require assertions.")
    iv.dps = 100
    raw = SELECTORS.read_bytes()
    receipt = json.loads(raw)
    owners, edges, _ = release.archive(archive)
    require(
        receipt["manifest_sha256"] == PIN
        and receipt["enclosure_owners"] == owners
        and (receipt["exterior_owner"], receipt["own_mark"]) == (203, 5),
        "source identity",
    )
    words, terms, swaps, _ = release.chamber(edges)
    require(len(words) == 30, "source sector")
    H = sum(terms, sp.zeros(30))
    inputs = preparations(swaps, receipt)
    energy = ((inputs[0] - inputs[1]) * H).trace()
    require(
        energy == sp.Rational(receipt["delta_energy_exact"]) > 0,
        "independent energy contrast",
    )
    plus, minus = populations(18 * H, inputs)
    delta = [u - v for u, v in zip(plus, minus)]

    def readings(t):
        mass = [p + interval(t) * d for p, d in zip(minus, delta)]
        logs = list(map(iv.ln, mass))
        return (
            -sum(p * x for p, x in zip(mass, logs)),
            -sum(d * x for d, x in zip(delta, logs)),
        )

    zero, one = readings(0), readings(1)
    half = readings(sp.Rational(1, 2))[0]
    max_bracket = [sp.Rational(v, 10**6) for v in (388328, 388329)]
    equal_bracket = [sp.Rational(v, 10**6) for v in (787055, 787056)]
    require(
        readings(max_bracket[0])[1] > 0 > readings(max_bracket[1])[1],
        "unique maximum bracket",
    )
    require(
        readings(equal_bracket[0])[0] > zero[0] > readings(equal_bracket[1])[0],
        "second equal-entropy preparation bracket",
    )

    # Two-sample Hoeffding for any fixed subset, followed by a union bound
    # over all 2^14 subsets. This also covers selecting the sign from counts.
    counts = receipt["counts"]
    n = receipt["simulated_draws_per_arm"]
    require(all(len(row) == 14 and sum(row) == n for row in counts), "count banks")
    observed = sp.Rational(sum(abs(a - b) for a, b in zip(*counts)), 2 * n)
    radius = iv.sqrt(iv.ln(100 * 2**14) / n)
    lower = interval(observed) - radius
    require(lower > 0, "outside receiver cannot discriminate")
    # The uniform 20-bit choice is the nearest grid point to the certified root.
    weight = sp.Rational(825288, 2**20)
    dyadic_difference = readings(weight)[0] - zero[0]
    observed_mixture = receiver_check(words, owners, edges, H, inputs, weight, energy)
    observed_mixture["ideal_entropy_difference_nats"] = enclosure(dyadic_difference, 12)
    return {
        "mixed_source_receiver": observed_mixture,
        "release": receipt["release"],
        "manifest_sha256": PIN,
        "selector_and_counts_sha256": hashlib.sha256(raw).hexdigest(),
        "owners": owners,
        "receiver": 203,
        "receiver_mark": 5,
        "entropy_nats_arms_minus_plus": [enclosure(zero[0]), enclosure(one[0])],
        "endpoint_slopes_nats": [enclosure(zero[1]), enclosure(one[1])],
        "maximizing_plus_weight": list(map(float, max_bracket)),
        "second_equal_entropy_plus_weight": list(map(float, equal_bracket)),
        "energy_gap_at_equal_entropy_contact_units": [
            enclosure(interval(equal_bracket[0] * energy))[0],
            enclosure(interval(equal_bracket[1] * energy))[1],
        ],
        "half_mixture_information_nats": enclosure(half - (zero[0] + one[0]) / 2),
        "external_bin_empirical_TV": str(observed),
        "external_bin_TV_lower_99": enclosure(lower)[0],
        "information_lower_99_from_external_counts_nats": enclosure(lower**2 / 2)[0],
        "draws_per_arm": n,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--run-directory", type=Path)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    result = run(args.run_directory)
    if args.verify:
        require(
            result == json.loads((HERE / "result.json").read_text()), "receipt mismatch"
        )
        print(
            "Verified stationary source entropy, equal-entropy energy gap and detector information bound."
        )
    else:
        print(json.dumps(result, indent=2))
