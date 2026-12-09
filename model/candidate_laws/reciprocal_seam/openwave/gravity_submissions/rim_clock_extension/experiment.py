"""Can the isolated 52–40 clock calibrate the full five-contact source?"""

import argparse
from hashlib import sha256
import json
from math import ceil, floor, log, sqrt
from pathlib import Path

from mpmath.ctx_iv import MPIntervalContext
import numpy as np
import sympy as sp

from .. import check_source_comparisons as survey

HERE = Path(__file__).resolve().parent
THERMAL = HERE.parent / "chamber_reference"
Q = sp.Rational
IV = MPIntervalContext()
IV.dps = 70


def require(condition, message):
    if not condition:
        raise ValueError(message)


def interval(q):
    q = Q(q)
    return IV.mpf(int(q.p)) / int(q.q)


def polynomial(coefficients, value):
    result = 0
    for coefficient in coefficients:
        result = result * value + interval(coefficient)
    return result


def clock_witness(matrix):
    # X+2Z on the guarded central A,B words, zero on every rejected word.
    return 2 * (matrix[0, 1] + matrix[0, 0] - matrix[1, 1])


def temperature_certificate(h18):
    """Isolate the active eigenvalues of the clock witness and sign every divided-difference coefficient."""
    n = h18.rows
    characteristic = h18.charpoly().as_poly()
    adj = sp.eye(n)
    numerators = []
    for coefficient in characteristic.all_coeffs()[1:]:
        numerators.append(clock_witness(adj))
        adj = h18 * adj + coefficient * sp.eye(n)
    numerator = sp.Poly.from_list(numerators, characteristic.gens)
    common = sp.gcd(numerator, characteristic)
    p, q = numerator.exquo(common), characteristic.exquo(common)
    roots = q.intervals(eps=Q(1, 10**60))
    require(q.degree() == len(roots) == 14, "fourteen active levels")
    levels, weights = [], []
    for (a, b), multiplicity in roots:
        require(multiplicity == 1, "simple pole")
        z = IV.mpf([interval(a).a, interval(b).b])
        levels.append(z / 18)
        weights.append(
            polynomial(p.all_coeffs(), z) / polynomial(q.diff().all_coeffs(), z)
        )
    power = sp.eye(n)
    moments = []
    for _ in range(4):
        moments.append(clock_witness(power))
        power = h18 * power / 18
    require(moments == [0, 0, 0, 1], "first four exact moments of H")

    certified = {}
    for sign in (-1, 1):
        nodes = [sign * x for x in levels]
        order = list(range(len(nodes)))
        if sign == -1:
            order.reverse()
        products = [IV.mpf(1) for _ in nodes]
        bounds = []
        for k, j in enumerate(order):
            value = sum(v * w for v, w in zip(products, weights, strict=True))
            if k < 3:
                require(value.a <= 0 <= value.b, "vanishing coefficient")
            else:
                require(sign * value > 0, "single sign for every nonzero coefficient")
                # Coarse rational bounds suffice. Certify them after conversion.
                lo = int(np.floor(float(value.a) * 1000)) - 1
                hi = int(np.ceil(float(value.b) * 1000)) + 1
                require(
                    interval(Q(lo, 1000)) <= value <= interval(Q(hi, 1000)),
                    "outward bounds",
                )
                bounds.append([sign, sign] if k == 3 else [lo / 1000, hi / 1000])
            products = [
                v * (x - nodes[j]) for v, x in zip(products, nodes, strict=True)
            ]
        certified["exp(-tH)" if sign < 0 else "exp(+tH)"] = bounds
    return certified


def guarded_readout(levels, frame, beta):
    weights = np.exp(-beta * (levels - levels[0]))
    weights /= weights.sum()
    rim = (frame[:2] * weights) @ frame[:2].T
    accepted = rim.trace()
    x = 2 * rim[0, 1] / accepted
    z = (rim[0, 0] - rim[1, 1]) / accepted
    return {
        k: round(float(v), 10)
        for k, v in dict(
            acceptance=accepted,
            x=x,
            z=z,
            change_in_opening_A_after_half_turn=-2 * (x + 2 * z) / 5,
        ).items()
    }


def energy_matched_comparison(words, h18, fields, owners, edges):
    """Use exact mixture energies and disjoint archival flux counts to test maximum entropy."""
    spec = survey.read(survey.MASS / "released_source/central-variance.json")
    bank = survey.read(THERMAL / "result.json")["receiver"]
    groups = {}
    for i, word in enumerate(words):
        key = (word[:2], tuple(sorted(word[2:4])), tuple(sorted(word[4:])))
        groups.setdefault(key, []).append(i)
    energies = []
    for source in (spec, spec["independent_comparison"]):
        arms = [0, 0]
        totals = [0, 0]
        for i, ids in enumerate(groups.values()):
            quota = Q(source["selector_weights"].get(str(i), "0"))
            arm = int(bool(quota < 0))
            totals[arm] += abs(quota)
            arms[arm] += abs(quota) * sum(h18[j, j] for j in ids) / (18 * len(ids))
        require(totals == [1, 1], "normalized source arms")
        energies.append(arms)

    # Exact Taylor trace bounds for exp(-beta*H). A common energy offset cancels.
    h = h18 / 18
    norm = max(sum(abs(v) for v in row) for row in h.tolist())
    charge_square = sp.diag(*[Q(int(v) ** 2, 18) for v in fields[:, 0]])
    maximum = max(charge_square.diagonal())
    denominators, energy_terms, score_terms = [], [], []
    term = sp.eye(len(words))
    degree = 20
    for k in range(degree + 1):
        denominators.append(term.trace())
        energy_terms.append((h * term).trace())
        score_terms.append(
            sum(
                a * b
                for a, b in zip(charge_square.diagonal(), term.diagonal(), strict=True)
            )
        )
        term = h * term / (k + 1)

    def expectation(beta, coefficients, operator_bound):
        size = abs(beta) * norm
        require(size < 1, "exponential range")
        tail = (
            size ** (degree + 1) / sp.factorial(degree + 1) / (1 - size / (degree + 2))
        )
        total = sum(x * (-beta) ** k for k, x in enumerate(denominators))
        tr = sum(x * (-beta) ** k for k, x in enumerate(coefficients))
        err = len(words) * tail
        require(
            tr > err * operator_bound and total > err,
            "positive numerator and denominator",
        )
        return (tr - err * operator_bound) / (total + err), (
            tr + err * operator_bound
        ) / (total - err)

    native_reads, _, _ = survey.optical(owners, edges, fields)
    scores = [Q(x) for x in bank["scores"]]
    mapping = dict(zip([Q(x) for x in bank["bins"]], scores, strict=True))
    require(
        all(
            mapping[Q(int(v), 81)] == q
            for v, q in zip(native_reads, charge_square.diagonal(), strict=True)
        ),
        "receiver 203 independently reads the central score",
    )
    output = []
    for arm, (name, coarse) in enumerate([("higher", -156128), ("lower", -141848)]):
        energy = (energies[0][arm] + 2 * energies[1][arm]) / 3
        a, b = Q(coarse, 10**6), Q(coarse + 1, 10**6)
        require(
            expectation(a, energy_terms, norm)[0]
            > energy
            > expectation(b, energy_terms, norm)[1],
            "strictly bracketed inverse temperature",
        )
        low, high = expectation((a + b) / 2, score_terms, maximum)
        # |d<O>/d beta| <= ||O|| * 2||H|| by covariance in the energy basis.
        delta = (b - a) * maximum * norm
        coarse_low = int(sp.floor(10**6 * (low - delta)))
        coarse_high = int(sp.ceiling(10**6 * (high + delta)))
        counts = bank["comparisons"]["weighed"]["counts"][arm]
        n = bank["virtual_copies_per_arm"]
        require(
            n == sum(counts) == 2**26
            and bank["observer"] == 203
            and bank["local_mark"] == 5,
            "held receiver counts",
        )
        estimate = float(sum(c * s for c, s in zip(counts, scores, strict=True)) / n)
        # Two two-sided Hoeffding intervals, plus the registered preparation allowance.
        width = float(maximum) * (sqrt(log(400) / (2 * n)) + 2e-7)
        require(
            estimate - width > coarse_high / 10**6,
            "receiver rejects the energy-matched Gibbs reference",
        )
        output.append(
            dict(
                arm=name,
                mean_action=round(float(energy), 10),
                beta_interval=[float(a), float(b)],
                gibbs_score_interval=[coarse_low / 10**6, coarse_high / 10**6],
                held_score_99=[
                    floor((estimate - width) * 1e9) / 1e9,
                    ceil((estimate + width) * 1e9) / 1e9,
                ],
            )
        )
    return output


def run():
    owners, edges, words, fields, _, action, levels, frame = survey.chamber()
    require(
        [i for i, w in enumerate(words) if w[2:] == (1, 1, 1, 1)] == [0, 1],
        "four sharp guards",
    )
    require(
        tuple(words[0][:2]) == (0, -3) and tuple(words[1][:2]) == (-3, 0),
        "opening orientation",
    )
    h18 = sp.Matrix(action)
    rim = h18[:2, :2] / 18
    require(
        rim[0, 0] - rim[1, 1] == Q(1, 2) and rim[0, 1] == -Q(1, 2),
        "same compressed clock",
    )
    path = survey.MASS / "source_stress/rim-reference.json"
    reference = survey.read(path)
    require(
        reference["manifest_sha256"] == survey.PIN
        and reference["bookings"]["source"]["rows"] == owners[:2],
        "reference and chamber identity",
    )
    beta = 2 / sqrt(5) * log((1 + 1 / sqrt(5)) / (1 - 1 / sqrt(5)))
    require(
        abs(
            reference["bookings"]["source"]["references"][0]["beta_per_contact_unit"]
            - beta
        )
        < 1e-14,
        "isolated thermometer",
    )
    inputs = [
        path,
        survey.MASS / "released_source/source.json",
        survey.MASS / "released_source/central-variance.json",
        THERMAL / "result.json",
        survey.CLOCK / "source.json",
    ]
    return dict(
        manifest_sha256=survey.PIN,
        input_sha256={
            p.name
            if p.name != "source.json"
            else p.parent.name + "/source.json": sha256(p.read_bytes()).hexdigest()
            for p in inputs
        },
        guarded_owners=owners[2:],
        newton_bounds=temperature_certificate(h18),
        example_guarded_readouts={
            k: guarded_readout(levels, frame, b)
            for k, b in (("1/8", 0.125), ("1/4", 0.25), ("isolated_thermometer", beta))
        },
        energy_matched_receiver=energy_matched_comparison(
            words, h18, fields, owners, edges
        ),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    result = run()
    path = HERE / "result.json"
    if args.verify:
        require(json.loads(path.read_bytes()) == result, "receipt changed")
    else:
        path.write_text(json.dumps(result, indent=2) + "\n")
    print(result["energy_matched_receiver"])
