"""Rational continuum and positive-density bounds for the ACT growth test."""

import argparse
from fractions import Fraction as Q
from functools import lru_cache
from hashlib import sha256
import json
from math import factorial, isqrt, lcm
from pathlib import Path

HERE = Path(__file__).resolve().parent
PARENT = HERE.parent
ROOT = PARENT.parents[2]
THETA = Q(9, 500)
DUAL = [
    361693,
    242445,
    -226763,
    -776268,
    -393377,
    425062,
    134806,
    1000000,
    -451419,
    -444389,
]
THRESHOLD = Q(19)
ETA = Q(99, 100)


def read_rows(path):
    return [
        [Q(v) for v in line.split()]
        for line in path.read_text().splitlines()
        if line.strip() and not line.startswith("#")
    ]


def inputs():
    folder = PARENT / "data"
    y = [r[0] for r in read_rows(folder / "clkk_bandpowers_act.txt")[2:-6]]
    B = read_rows(folder / "binning_matrix_act.txt")[2:-6]
    covariance = read_rows(folder / "covmat_act_cmbmarg.txt")[2:-6]
    C = [[v * Q(791, 780) for v in row[2:-6]] for row in covariance]
    assert len(y) == 10 and len(B) == 10 and len(C) == 10
    return y, B, C


def dot(x, y):
    return sum(a * b for a, b in zip(x, y, strict=True))


def variance(w, C):
    return sum(w[i] * w[j] * C[i][j] for i in range(len(w)) for j in range(len(w)))


def sqrt_up(x, bits=80):
    numerator = x.numerator * 2 ** (2 * bits)
    denominator = x.denominator
    result = isqrt(numerator // denominator)
    if result * result * denominator < numerator:
        result += 1
    return Q(result, 2**bits)


@lru_cache(None)
def distance_lower(z, n=512):
    h, om, orr = Q("0.6736"), Q(".1430"), Q(".0000418")
    vacuum = h * h - om - orr
    dz = z / n
    result = (
        Q("299792.458")
        / 100
        * dz
        * sum(
            1 / sqrt_up(om * (1 + j * dz) ** 3 + orr * (1 + j * dz) ** 4 + vacuum)
            for j in range(1, n + 1)
        )
    )
    return Q(result.numerator * 10**6 // result.denominator, 10**6)


def moments(n):
    v = [Q(2, (2 * k + 1) * (2 * k + 2) * factorial(k)) for k in range(n + 1)]
    square = [sum(v[j] * v[k - j] for j in range(k + 1)) for k in range(n + 1)]
    return [
        factorial(k) * sum(v[j] * square[k - j] for j in range(k + 1))
        for k in range(n + 1)
    ]


def polynomial_certificate(B, tree=None):
    terms = {
        ell: sum(Q(w) * B[i][ell] for i, w in enumerate(DUAL))
        for ell in range(len(B[0]))
    }
    terms = {ell: c for ell, c in terms.items() if c}
    denominator = lcm(*(c.denominator for c in terms.values()))
    integer = {ell: int(c * denominator) for ell, c in terms.items()}
    degree = 64
    moment = moments(degree)
    powers = {ell: 1 for ell in integer}
    coefficients = []
    for k in range(degree + 1):
        value = sum(integer[ell] * powers[ell] for ell in integer)
        coefficients.append(
            (-1) ** k
            * moment[k]
            / factorial(2 * k + 1)
            * Q(value, denominator * 4**k)
            * THETA ** (2 * k)
        )
        for ell in powers:
            powers[ell] *= (2 * ell + 1) ** 2
    total = sum(abs(c) for c in terms.values())
    largest = Q(2 * max(terms) + 1, 2) * THETA
    remainder = (
        total * (3 * largest * largest) ** (degree + 1) / factorial(2 * degree + 3)
    )
    second = (
        THETA
        * THETA
        / 6
        * sum(abs(c) * Q(2 * ell + 1, 2) ** 2 for ell, c in terms.items())
    )

    @lru_cache(None)
    def value(t):
        result = Q(0)
        for c in reversed(coefficients):
            result = result * t * t + c
        return result

    leaves = []

    def visit(a, b, node=None, depth=0):
        upper = max(value(a), value(b)) + remainder + second * (b - a) ** 2 / 8
        if node is None:
            if upper <= 0:
                leaves.append(upper)
                return ["L"]
            assert depth < 20, "No continuum certificate at this subdivision"
            mid = (a + b) / 2
            return ["S", visit(a, mid, depth=depth + 1), visit(mid, b, depth=depth + 1)]
        if node == ["L"]:
            assert upper <= 0
            leaves.append(upper)
            return node
        assert node[0] == "S" and len(node) == 3
        mid = (a + b) / 2
        visit(a, mid, node[1], depth + 1)
        visit(mid, b, node[2], depth + 1)
        return node

    output = visit(Q(0), Q(1), tree)
    return output, dict(
        leaves=len(leaves),
        maximum_support_upper=str(max(leaves)),
        maximum_support_upper_float=float(max(leaves)),
        endpoint_remainder_upper=str(remainder),
        second_derivative_upper=str(second),
        series_degree=degree,
    )


def ratio_upper(y, C, i, j):
    if y[i] * y[i] <= THRESHOLD * C[i][i]:
        return None

    def allowed(r):
        mean = r * y[i] - y[j]
        var = C[j][j] - 2 * r * C[i][j] + r * r * C[i][i]
        return mean >= 0 and mean * mean >= THRESHOLD * var

    lo = Q(0)
    hi = Q(1)
    while not allowed(hi):
        hi *= 2
    for _ in range(64):
        mid = (lo + hi) / 2
        if allowed(mid):
            hi = mid
        else:
            lo = mid
    assert allowed(hi)
    return hi


def population_bounds(models, B, y, C):
    alpha, beta, gamma = Q(38, 1155), -Q(1780, 124509), Q(131792, 622545)
    A = 48 * alpha
    assert (1 - Q(1, 10000)) * (A + beta) / A > ETA
    row_sums = [sum(row) for row in B]
    cuts = list(map(Q, [".01", ".03", ".1", ".21", ".5", "1", "2", "3"]))
    distances = {cut: distance_lower(cut) for cut in cuts}
    ratio = {
        (i, j): ratio_upper(y, C, i, j) for i in range(10) for j in range(10) if i != j
    }
    v = [Q(0)] * 10
    v[0] = Q(1, 2)
    v[-1] = -1
    required = dot(v, y) - sqrt_up(THRESHOLD * variance(v, C))
    assert required > 0
    ellmax = max(ell for ell, b in enumerate(B[-1]) if b) + Q(1, 2)
    assert ETA * Q(25, 36) * row_sums[-1] >= Q(1, 2) * row_sums[0]
    gain = (Q(3, 2) * Q(".1430") * 10000 / Q("299792.458") ** 2) ** 2
    exp_half_upper = Q(164873, 100000)
    exponential_upper = sum(Q(1, 2) ** k / factorial(k) for k in range(33)) + Q(
        1, 2
    ) ** 33 / factorial(33) / (1 - Q(1, 68))
    assert exponential_upper < exp_half_upper
    last_distance_lower = distance_lower(Q(20))
    J = Q(0)
    for theta, coefficient in [
        (Q(3, 500), Q("7.70205e-8")),
        (Q(1, 40), Q("1.601137e-7")),
    ]:
        aa = 1 / (exp_half_upper * theta)
        bb = exp_half_upper / theta
        J += sqrt_up(coefficient * Q(8, 3) / aa) * (bb * bb - aa * aa) / 2
    summary = {}
    for name, record in models.items():
        L = Q(str(record["side_mpc"]))
        R = sqrt_up(Q(3)) * L / 2
        # The filling/count are copied from the owning homogeneous source record.
        base = json.loads(
            (ROOT / "code/cosmology/paid_trail_bao/pooled_ordinary.json").read_text()
        )["homogeneous"]["tests"][name]
        n = base["inferred_tiles"]
        p = Q(str(base["filling"]))
        w = 6 * p * p * (1 - p) ** 2 * Q(448, 2110)
        assert n * w < Q(1, 10000)
        low = n * w - Q(n * (n - 1), 2) * w * w
        high = n * w
        D = A * n + gamma
        mean_low = D * low + beta * n * w
        mean_high = D * high + beta * n * w
        assert mean_low > 0
        power_upper = Q(121, 143) ** 2 * L**3 * (D + beta) * mean_high / mean_low**2
        support_distance = ellmax * R
        zmax = next(
            z
            for z in map(Q, [".1", ".2", ".5", "1", "2", "5", "10", "20", "1100"])
            if distance_lower(z) > support_distance
        )
        H = (
            power_upper
            * gain
            * (1 + zmax) ** 2
            * Q(1, 2)
            * row_sums[0]
            * support_distance
        )
        growth2_lower = required / H
        Mmin = D + beta * n
        power_lower = (
            Q(119, 143) ** 2 * L**3 * low * (1 - high) * Mmin**2 / mean_high**2
        )
        witness_upper = []
        for theta, coefficient in [
            (Q(3, 500), Q("7.70205e-8")),
            (Q(1, 40), Q("1.601137e-7")),
        ]:
            a = L / (exp_half_upper * theta)
            b = L * exp_half_upper / theta
            assert b < last_distance_lower
            witness_upper.append(
                coefficient
                * Q(8, 3)
                / (a * power_lower * gain * (1 - b / last_distance_lower) ** 2)
            )
        witness_growth2_upper = max(witness_upper)
        anchor_radius = L / Q(10**9)
        assert distance_lower(Q(1, 100)) > anchor_radius
        chi_upper = Q("299792.458") / Q("67.36") * Q("1089.92")
        A_grav = Q(3, 2) * Q(".1430") * 10000 / Q("299792.458") ** 2
        delta_integral = A_grav * (
            Q("1.01") * anchor_radius**2 / 2
            + Q(1, 10**60) * Q("1090.92") * chi_upper**2 / 2
        )
        delta_variance = power_upper / L**3 * delta_integral**2
        extension_factor = (
            4
            * Q(355, 113)
            * (2 * J * sqrt_up(delta_variance, bits=256) + delta_variance)
        )
        extension_bands = [
            extension_factor * sum(b / Q(2 * ell + 1) for ell, b in enumerate(row))
            for row in B
        ]
        fractions = {}
        for cut, chi in distances.items():
            lows = []
            for row in B:
                low_window = Q(0)
                for ell, b in enumerate(row):
                    if not b:
                        continue
                    q2 = (Q(2 * ell + 1, 2) * R / chi) ** 2
                    if q2 < 6:
                        low_window += b * (1 - q2 / 6) ** 2
                lows.append(ETA * low_window)
            best = (Q(0), None, None)
            for (i, j), maximum in ratio.items():
                if maximum is None or not lows[j]:
                    continue
                factor = lows[j] / row_sums[i]
                fraction = 1 - maximum / factor
                if fraction > best[0]:
                    best = (fraction, i, j)
            fractions[str(cut)] = dict(
                fraction_lower=float(best[0]),
                fraction_lower_exact=str(best[0]),
                reference_bin=best[1],
                comparison_bin=best[2],
            )
        summary[name] = dict(
            radius_upper_mpc=float(R),
            quiet_probability_upper=str(high),
            power_normalization_upper_exact=str(power_upper),
            positive_contrast_required_exact=str(required),
            kernel_support_distance_upper_mpc=float(support_distance),
            redshift_upper_for_positive_contrast_support=str(zmax),
            maximum_growth_squared_necessary_lower=float(growth2_lower),
            maximum_growth_squared_necessary_lower_exact=str(growth2_lower),
            witness_growth_squared_upper=float(witness_growth2_upper),
            witness_growth_squared_upper_exact=str(witness_growth2_upper),
            witness_preserves_fixed_mean_nonnegative_density=bool(
                witness_growth2_upper < 1 - Q(1, 10**100)
            ),
            normalization_extension_band_difference_upper=[
                float(v) for v in extension_bands
            ],
            normalization_extension_band_difference_upper_exact=[
                str(v) for v in extension_bands
            ],
            power_normalization_lower_exact=str(power_lower),
            bounded_growth_g_le_one_fails_nominal_region=bool(growth2_lower > 1),
            low_redshift_fractions=fractions,
        )
    return summary


def run(existing=None):
    y, B, C = inputs()
    tree, window = polynomial_certificate(
        B, None if existing is None else existing["tree"]
    )
    surplus = dot(DUAL, y)
    var = variance(DUAL, C)
    assert surplus > 0 and surplus * surplus > THRESHOLD * var
    positive = [max(0, w) for w in DUAL]
    low_requirement = surplus - sqrt_up(THRESHOLD * var)
    positive_total_upper = dot(positive, y) + sqrt_up(THRESHOLD * variance(positive, C))
    assert low_requirement > 0 and positive_total_upper > 0
    low_fraction = low_requirement / positive_total_upper
    chi = distance_lower(Q(21, 100))
    assert chi > Q("15.26") / THETA
    x = Q(19, 2)
    upper_tail = sum(x**k / factorial(k) for k in range(5)) / sum(
        x**k / factorial(k) for k in range(81)
    )
    assert upper_tail < Q(1, 20)
    models = json.loads((PARENT / "results.json").read_text())["models"]
    source_paths = [
        Path(__file__),
        HERE / "PROOF.md",
        HERE / "PROTOCOL.md",
        PARENT / "results.json",
        ROOT / "code/cosmology/paid_trail_bao/pooled_ordinary.json",
        PARENT / "data/clkk_bandpowers_act.txt",
        PARENT / "data/binning_matrix_act.txt",
        PARENT / "data/covmat_act_cmbmarg.txt",
    ]
    hashes = {
        str(p.relative_to(ROOT)): sha256(p.read_bytes()).hexdigest()
        for p in source_paths
    }
    return dict(
        sha256=hashes,
        scope="Exact decimal-input continuum certificate inside the declared Limber mean-vector and Gaussian-covariance model.",
        theta_max=str(THETA),
        dual=DUAL,
        tree=tree,
        window=window,
        covariance_distance_lower_exact=str(surplus * surplus / var),
        covariance_distance_lower=float(surplus * surplus / var),
        threshold=str(THRESHOLD),
        required_below_z_0p21_positive_dual_weighted_bandpower_fraction_lower=float(
            low_fraction
        ),
        required_below_z_0p21_positive_dual_weighted_bandpower_fraction_lower_exact=str(
            low_fraction
        ),
        chi2_10_tail_at_19_upper=float(upper_tail),
        chi_at_z_0p21_lower_mpc=float(chi),
        maximum_pool_side_mpc_upper="15.26",
        all_growth_high_redshift_only_condition="No source power below z=0.21; actual fixed uniform-cube profiles and positive Limber amplitudes.",
        finite_support_and_multiplier_bounds=population_bounds(models, B, y, C),
    )


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--write", action="store_true")
    args = cli.parse_args()
    path = HERE / "certificate.json"
    old = None if args.write else json.loads(path.read_text())
    out = run(old)
    if args.write:
        path.write_text(json.dumps(out, indent=2) + "\n")
    else:
        assert old == out
    print(
        "Rational positive-history certificate:",
        out["window"]["leaves"],
        "leaves; distance lower",
        out["covariance_distance_lower"],
        ">19; z>=0.21 alone cannot fit in the declared Limber cone.",
    )


if __name__ == "__main__":
    main()
