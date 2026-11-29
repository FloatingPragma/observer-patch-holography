"""Exact short-flight bridge strain/work and native modular-source comparison."""

import argparse
import hashlib
import json
import math
from fractions import Fraction
from pathlib import Path

import numpy as np
import sympy as sp
from mpmath import iv
from scipy.sparse.linalg import expm_multiply

from matched_einstein_limit.native_overlap_stress.physical_attachment import (
    regional_records as prior,
)
from matched_einstein_limit.source_implication.directional_stress import bridge
from matched_einstein_limit.source_implication.directional_stress.traction import strain

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[4]
DEGREE = 64


def count_work(populations):
    trials = 2**68
    batch = 2**62
    seed = 5183940
    rng = np.random.default_rng(seed)
    u = math.sqrt(math.log(2 * 6 / 0.005) / (2 * trials))
    observed = {}
    records = {}
    for name, p in populations.items():
        own = {}
        for direction, scores in (
            ("stretch", np.array([0.0, 2.0, 2.25])),
            ("compression", np.array([0.0, -8 / 3, -3.0])),
        ):
            counts = [0, 0, 0]
            for _ in range(trials // batch):
                sample = rng.multinomial(batch, p)
                counts = [a + int(b) for a, b in zip(counts, sample, strict=True)]
            assert sum(counts) == trials
            mean = sum(
                float(n / trials) * v for n, v in zip(counts, scores, strict=True)
            )
            expected = float(np.dot(p, scores))
            halfwidth = (max(scores) - min(scores)) * u
            assert abs(mean - expected) <= halfwidth
            own[direction] = dict(
                counts=counts, released_work_mean=mean, sampling_halfwidth=halfwidth
            )
        observed[name] = (
            own["stretch"]["released_work_mean"]
            - own["compression"]["released_work_mean"]
        ) / (7 / 12)
        records[name] = own
    return dict(
        trials_per_direction=trials,
        seed=seed,
        coverage=0.995,
        all_outcome_order=["outside", "symmetric", "antisymmetric"],
        records=records,
        work_estimates=observed,
        source_contrast_sampling_halfwidth=18 * u,
        provenance="Independent synthetic count cohorts from exact native contact probabilities; no physical acquisition claimed.",
    )


def material_calibration():
    trials = 2**32
    rng = np.random.default_rng(5183941)
    u = math.sqrt(math.log(2 * 18 / 0.005) / (2 * trials))
    records = {}
    for s in (1.0, 0.75, 4 / 3):
        for law, dwell in (("fixed_material", 8 * s), ("exchange_only", 8.0)):
            own = {}
            for name, w, t in (
                ("outside_dwell", dwell, math.pi / 32),
                ("exchange", s, math.pi / 4),
            ):
                p = (1 + math.cos(w * t)) / 2
                n = int(rng.binomial(trials, p))
                f = n / trials
                lo = math.acos(min(1.0, max(-1.0, 2 * (f + u) - 1))) / t - 1e-12
                hi = math.acos(min(1.0, max(-1.0, 2 * (f - u) - 1))) / t + 1e-12
                assert lo < w < hi
                own[name] = dict(
                    plus=n, minus=trials - n, exposure=t, frequency_interval=[lo, hi]
                )
            a, b = (
                own["outside_dwell"]["frequency_interval"],
                own["exchange"]["frequency_interval"],
            )
            own["material_index_interval"] = [a[0] / b[1], a[1] / b[0]]
            # A separate sharp-endpoint position read calibrates the ruler.
            p = math.sin(s / 2) ** 2
            hits = int(rng.binomial(trials, p))
            f = hits / trials
            lo = 2 * math.asin(math.sqrt(max(0.0, f - u))) - 1e-12
            hi = 2 * math.asin(math.sqrt(min(1.0, f + u))) + 1e-12
            assert lo < s < hi
            own["endpoint_flip"] = dict(
                opposite_endpoint=hits,
                same_endpoint=trials - hits,
                exposure=1.0,
                frequency_interval=[lo, hi],
            )
            records[f"{law}/{s}"] = own
    reference = records["fixed_material/1.0"]["endpoint_flip"]["frequency_interval"]
    lengths = {}
    for key, row in records.items():
        r = row["endpoint_flip"]["frequency_interval"]
        lengths[key] = [reference[0] / r[1], reference[1] / r[0]]
    assert (
        records["fixed_material/0.75"]["material_index_interval"][1]
        < records["exchange_only/0.75"]["material_index_interval"][0]
    )
    assert (
        records["exchange_only/1.3333333333333333"]["material_index_interval"][1]
        < records["fixed_material/1.3333333333333333"]["material_index_interval"][0]
    )
    return dict(
        trials_per_setting=trials,
        coverage=0.995,
        frequency_alias_ranges=dict(outside_dwell=[0, 16], exchange=[0, 2]),
        records=records,
        reference_normalized_length_intervals=lengths,
        assumptions="Coherent outside rail, swap-symmetric isolated blank two-port contact, spectator head factors, fixed native exchange clock and no hidden levels.",
    )


def rational_iv(z):
    z = sp.Rational(z)
    return iv.mpf(int(z.p)) / int(z.q)


def norm_f(a):
    return iv.sqrt(
        sum(rational_iv(r * r + i * i) for z in a for r, i in [z.as_real_imag()])
    )


def trace_pair(a, b):
    return sum(
        ar * br - ai * bi
        for j in range(4)
        for k in range(4)
        for ar, ai in [a[j, k].as_real_imag()]
        for br, bi in [b[k, j].as_real_imag()]
    )


def real_effect(wave, sign):
    real = sp.Matrix(
        4,
        4,
        lambda i, j: sum(
            wave[i + 4 * k, j].as_real_imag()[0] * (1 if k == 0 else sign)
            for k in (0, 1)
        ),
    )
    imaginary = sp.Matrix(
        4,
        4,
        lambda i, j: sum(
            wave[i + 4 * k, j].as_real_imag()[1] * (1 if k == 0 else sign)
            for k in (0, 1)
        ),
    )
    a = (real.T * real + imaginary.T * imaginary) / 2
    b = (real.T * imaginary - imaginary.T * real) / 2
    return a + sp.I * b


def exact_wave(h):
    """Integer powers with base2^30 limbs, then exact rational Taylor sum."""
    assert np.array_equal(h.data, h.data.astype(np.int64))
    h = h.astype(np.int64)
    assert (h - h.T).count_nonzero() == 0
    row = int(abs(h).sum(axis=1).max())
    assert row < 64
    base = 2**30
    limbs = math.ceil((DEGREE + 1) * math.log2(max(2, row)) / 30) + 2
    digits = np.zeros((limbs, h.shape[0], 4), dtype=np.int64)
    digits[0, 20:24] = np.eye(4, dtype=np.int64)
    target = [4 * p + k for p in (1, 38) for k in range(4)]
    sums = [[Fraction(0) for _ in range(4)] for _ in target]
    assert row * (base + 1) < 2**62
    assert row**DEGREE < base ** (limbs - 1)
    for order in range(DEGREE + 1):
        if order % 2 == 0:
            parity = (-1) ** (order // 2)
        else:
            parity = (-1) ** ((order - 1) // 2)
        denominator = 8**order * math.factorial(order)
        for i, node in enumerate(target):
            for j in range(4):
                value = sum(int(digits[k, node, j]) << (30 * k) for k in range(limbs))
                term = Fraction(parity * value, denominator)
                # Store the real and -i imaginary Taylor sums separately.
                if order % 2 == 0:
                    sums[i][j] += term
        if order == 0:
            imaginary = [[Fraction(0) for _ in range(4)] for _ in target]
        if order % 2:
            for i, node in enumerate(target):
                for j in range(4):
                    value = sum(
                        int(digits[k, node, j]) << (30 * k) for k in range(limbs)
                    )
                    imaginary[i][j] -= Fraction(parity * value, denominator)
        if order < DEGREE:
            carry = np.zeros((h.shape[0], 4), dtype=np.int64)
            nxt = np.empty_like(digits)
            for k in range(limbs):
                product = h @ digits[k] + carry
                if k == limbs - 1:
                    nxt[k] = product
                else:
                    nxt[k] = product & (base - 1)
                    carry = product >> 30
            assert np.max(abs(nxt[-1])) <= 1
            digits = nxt
    wave = sp.Matrix(
        8,
        4,
        lambda i, j: sp.Rational(sums[i][j].numerator, sums[i][j].denominator)
        + sp.I * sp.Rational(imaginary[i][j].numerator, imaginary[i][j].denominator),
    )
    radius = sp.Rational(row, 8)
    tail = rational_iv(
        3 ** math.ceil(radius) * radius ** (DEGREE + 1) / math.factorial(DEGREE + 1)
    )
    assert tail.b < iv.mpf("1e-38")
    # Independent floating propagator control; it is not the tail certificate.
    initial = np.zeros((h.shape[0], 4))
    initial[20:24] = np.eye(4)
    a = (-1j / 8) * h
    check = expm_multiply(a, initial, traceA=a.diagonal().sum())[target]
    assert np.max(abs(check - np.array(wave, dtype=complex))) < 1e-13
    return wave, dict(
        twice_H_row_sum=row,
        degree=DEGREE,
        integer_limb_bits=30,
        fixed_limb_count=limbs,
        unitary_operator_tail_upper=float(tail.b),
        independent_expm_control_passed=True,
    )


def partial(a, left):
    if left:
        return sp.Matrix(
            2, 2, lambda i, j: sum(a[2 * i + k, 2 * j + k] for k in range(2))
        )
    return sp.Matrix(2, 2, lambda i, j: sum(a[2 * k + i, 2 * k + j] for k in range(2)))


def visible_collar(effects):
    first = [e - sp.kronecker_product(partial(e, True) / 2, sp.eye(2)) for e in effects]
    common = sum((partial(e, False) for e in first), sp.zeros(2)) / 4
    result = [e - sp.kronecker_product(sp.eye(2), common) for e in first]
    assert all(partial(e, True) == sp.zeros(2) for e in result)
    assert sum((partial(e, False) for e in result), sp.zeros(2)) == sp.zeros(2)
    return result


def run():
    iv.dps = 60
    board = bridge.native.iso.pairing.formation.federation(1)
    route = bridge.native.iso.pairing.formation.region(board)
    assert list(map(int, route[1:3])) == [1, 38]
    declared = strain.observables([1, 38], list(map(int, route)))["full_seam"] / 2
    np.testing.assert_array_equal(
        declared, np.kron(np.array([[8.5, -0.5], [-0.5, 8.5]]), np.eye(4))
    )
    blocks, _, _, _, rad = prior.front.inputs()
    rad += sp.Rational("1e-12")
    total = sum(blocks, sp.zeros(4))
    right = partial(total, False)
    products = [sp.kronecker_product(partial(x, True), right) for x in blocks]
    stocks = dict(
        reference=blocks, ordinary_dephased=[total / 2] * 2, collar_product=products
    )
    effects = []
    outcomes = []
    certificates = []
    for odd in (False, True):
        h = bridge.native.generator(board, route, -1, odd)
        wave, cert = exact_wave(h)
        plus = real_effect(wave, 1)
        minus = real_effect(wave, -1)
        effects.append(8 * plus + 9 * minus)
        outcomes.append([sp.eye(4) - plus - minus, plus, minus])
        certificates.append(cert)
    centers = {
        name: sum(trace_pair(e, x) for e, x in zip(effects, stock, strict=True))
        for name, stock in stocks.items()
    }
    ordinary_functionals = [
        (effects[1] - effects[0]) / 2,
        (effects[0] - effects[1]) / 2,
    ]
    visible = visible_collar(effects)
    tail = max(row["unitary_operator_tail_upper"] for row in certificates)
    numerical = 9 * (2 * tail + tail * tail)
    ordinary_error = (
        rational_iv(rad) * norm_f(sp.diag(*ordinary_functionals)) + numerical
    )
    collar_error = (
        rational_iv(7 * rad + 8 * rad**2) * norm_f(sp.diag(*visible)) + numerical
    )
    intervals = {}
    for name, error in (
        ("ordinary_dephased", ordinary_error),
        ("collar_product", collar_error),
    ):
        center = rational_iv(centers[name] - centers["reference"])
        intervals[name] = prior.bounds(
            center + iv.mpf([-float(error.b), float(error.b)])
        )
    source = json.loads((HERE.parent / "modular_score/results.json").read_text())
    entropy = {
        name: source["active"][name]["total"]["native_entropy_component_interval"]
        for name in intervals
    }
    populations = {
        name: [
            float(
                sum(
                    trace_pair(ends[k], x)
                    for ends, x in zip(outcomes, stock, strict=True)
                )
            )
            for k in range(3)
        ]
        for name, stock in stocks.items()
    }
    assert all(abs(sum(p) - 1) < 1e-12 and min(p) >= 0 for p in populations.values())
    counts = count_work(populations)
    calibration = material_calibration()
    lengths = calibration["reference_normalized_length_intervals"]
    stretch = lengths["fixed_material/0.75"]
    compression = lengths["fixed_material/1.3333333333333333"]
    scale_difference = iv.mpf([1 / compression[1], 1 / compression[0]]) - iv.mpf(
        [1 / stretch[1], 1 / stretch[0]]
    )
    assert (
        scale_difference.a > 0
        and scale_difference.a < iv.mpf(7) / 12 < scale_difference.b
    )
    calibration_factor = (iv.mpf(7) / 12) / scale_difference
    measured = {}
    for name, error in (
        ("ordinary_dephased", ordinary_error),
        ("collar_product", collar_error),
    ):
        center = counts["work_estimates"][name] - counts["work_estimates"]["reference"]
        width = counts["source_contrast_sampling_halfwidth"] + float(error.b) + 1e-12
        measured[name] = prior.bounds(
            iv.mpf([center - width, center + width]) * calibration_factor
        )
    gain = iv.mpf(entropy["ordinary_dephased"]) / iv.mpf(measured["ordinary_dephased"])
    prediction = gain * iv.mpf(measured["collar_product"])
    difference = prediction - iv.mpf(entropy["collar_product"])
    assert (
        measured["ordinary_dephased"][0] > 0
        and measured["collar_product"][1] < 0
        and difference.b < 0
    )
    # Exact two-sided work: (R(3/4)-R(4/3))/(4/3-3/4)=B.
    splus, sminus = sp.Rational(3, 4), sp.Rational(4, 3)
    assert sp.simplify(((1 - splus) - (1 - sminus)) / (sminus - splus)) == 1
    N, ell, s = sp.symbols("N ell s", positive=True)
    assert (N / ell).subs({N: 1, ell: 1 / s}) == (N / ell).subs({N: s, ell: 1})
    paths = [
        Path(__file__),
        HERE / "DESIGN.md",
        HERE.parent / "modular_score/results.json",
        Path(bridge.native.generator.__code__.co_filename),
        Path(prior.front.__file__),
        Path(strain.__file__),
    ]
    return dict(
        scope="Same80-cell vacancy source, sharp launch5, exposure1/4; interrupted bridge(1,38) fixed-material operational strain.",
        action_law="H_e(s)=s*(P_minus+8D), length_reading=1/s, outside-referenced material index8.",
        certificates=certificates,
        outcome_order=["outside", "symmetric", "antisymmetric"],
        outcome_populations=populations,
        work_reference_means={n: float(v) for n, v in centers.items()},
        certified_population_work_intervals=intervals,
        work_slope_intervals=measured,
        acquisition=counts,
        independent_material_calibration=calibration,
        common_geometric_calibration=dict(
            two_sided_scale_difference=prior.bounds(scale_difference),
            work_factor=prior.bounds(calibration_factor),
            scope="The same positive clock/ruler factor multiplies both work arms and cancels in their exact ordinary-normalized ratio; displayed intervals conservatively propagate it separately.",
        ),
        coverage="The new work/material counts jointly have coverage>=0.99. Combining with the separately frozen0.99 modular-score envelope gives>=0.98 by a union bound; all population/source bounds are deterministic conditional on their stated preparation domain.",
        ordinary_only_gain=prior.bounds(gain),
        held_modular_prediction=prior.bounds(prediction),
        held_modular_observed=entropy["collar_product"],
        prediction_minus_observed=prior.bounds(difference),
        source_error_halfwidths=dict(
            ordinary=float(ordinary_error.b), collar=float(collar_error.b)
        ),
        forward_reverse=dict(
            stretch_scale="3/4",
            compression_scale="4/3",
            released_work_scores_stretch=[0, 2, "9/4"],
            released_work_scores_compression=[0, "-8/3", -3],
            exact_difference_normalization="7/12",
        ),
        lapse_strain_identity="H(1,1/s)=H(s,1)=s*b for all source preparations and all measurement histories using this same action. Operational first-arrival length1/s is measured; decomposition into proper length and local lapse is not selected by these contact records alone.",
        source_hashes={
            str(p.relative_to(ROOT)): hashlib.sha256(p.read_bytes()).hexdigest()
            for p in paths
        },
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    data = run()
    if args.write:
        (HERE / "results.json").write_text(
            json.dumps(data, indent=2, allow_nan=False) + "\n"
        )
    else:
        assert json.loads((HERE / "results.json").read_text()) == data
    print(json.dumps(data, indent=2))
    print("Exact quarter-time strain-work and source comparison verified")


if __name__ == "__main__":
    main()
