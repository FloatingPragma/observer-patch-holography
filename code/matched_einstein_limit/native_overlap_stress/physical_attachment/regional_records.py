"""Time-matched entropy/source comparison on one complete waiting instrument.

The primary entropy is classical-quantum, before the terminal Pauli analysis.
Bank is an independent setting; receiving/complement, parity, accepted head,
outside and overflow are outcomes. The fully classical pointer algebra is a
separate control. No acceptance or receiver-flag postselection is made.
"""

import argparse
import hashlib
import json
import math
from pathlib import Path

from mpmath import iv
import numpy as np
import sympy as sp

from matched_einstein_limit.native_common_geometry.metric_test import generate
from matched_einstein_limit.native_overlap_stress.measure import source
from matched_einstein_limit.source_implication import signed_transfers
from matched_einstein_limit.source_implication.common_front import certificate as front

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[3]
NAMES = ("ordinary_dephased", "collar_product")


def bounds(x):
    low, high = float(x.a), float(x.b)
    # The relative guard also covers endpoint conversion at the much larger
    # calibration gains; rounding their12th decimal can lose several ulps.
    return [
        math.nextafter(low - 1e-12 * max(1, abs(low)), -math.inf),
        math.nextafter(high + 1e-12 * max(1, abs(high)), math.inf),
    ]


def real_iv(lo, hi):
    return iv.mpf([lo, hi])


def exact_source_dominance():
    mid, _, _, _, radius = front.inputs()
    total = sum(mid, sp.zeros(4))
    right = sp.Matrix(
        2, 2, lambda i, j: sum(total[2 * k + i, 2 * k + j] for k in range(2))
    )
    left = [
        sp.Matrix(2, 2, lambda i, j: sum(m[2 * i + k, 2 * j + k] for k in range(2)))
        for m in mid
    ]
    stocks = {
        "ordinary_dephased": [total / 2] * 2,
        "collar_product": [sp.kronecker_product(m, right) for m in left],
    }
    for name, blocks in stocks.items():
        # This margin covers reference HS error and the marginal/product map.
        allowance = 10 * radius + sp.Rational("1e-11")
        for x, y in zip(mid, blocks, strict=True):
            a = 3 * x - y - allowance * sp.eye(4)
            assert all(a[:j, :j].det() > 0 for j in range(1, 5)), name
    for x in mid:
        a = x - (sp.Rational(".019") + radius + sp.Rational("1e-12")) * sp.eye(4)
        assert all(a[:j, :j].det() > 0 for j in range(1, 5))
    return {
        "relative_source_direction_bound": 2,
        "source_HS_radius": float(radius) + 1e-12,
        "source_minimum_eigenvalue_lower": 0.019,
        "proof": "Exact principal minors of 3*reference-stock, with 10*r source-neighborhood margin; exact principal minors also certify the reference floor 0.019. CP maps preserve the resulting order bounds.",
    }


def certified_log(a, minimum_lower):
    a = (a + a.conj().T) / 2
    eigen, u = np.linalg.eigh(a)
    assert eigen.min() > 0.001
    k = (u * (-np.log(eigen))) @ u.conj().T
    k = (k + k.conj().T) / 2
    exact = sp.Matrix(
        [
            [
                sp.Rational(float(z.real)) + sp.I * sp.Rational(float(z.imag))
                for z in row
            ]
            for row in a
        ]
    )
    assert all(
        (exact - sp.Rational(str(minimum_lower)) * sp.eye(4))[:j, :j].det() > 0
        for j in range(1, 5)
    )

    def complex_iv(z):
        r, i = z.as_real_imag()
        return iv.mpc(iv.mpf(int(r.p)) / int(r.q), iv.mpf(int(i.p)) / int(i.q))

    g = [[iv.mpc(-float(z.real), -float(z.imag)) for z in row] for row in k]
    assert max(sum(abs(z) for z in row).b for row in g) < 16
    term = [[iv.mpc(int(i == j)) for j in range(4)] for i in range(4)]
    total = [row[:] for row in term]
    for order in range(1, 121):
        term = [
            [
                sum(term[i][j] * g[j][column] for j in range(4)) / order
                for column in range(4)
            ]
            for i in range(4)
        ]
        total = [[total[i][j] + term[i][j] for j in range(4)] for i in range(4)]
    tail = iv.mpf(3) ** 16 * iv.mpf(16) ** 121 / math.factorial(121)
    residual = iv.sqrt(
        sum(
            (abs(total[i][j] - complex_iv(exact[i, j])) + tail) ** 2
            for i in range(4)
            for j in range(4)
        )
    )
    e = residual / (iv.mpf(".001") - residual)
    assert e.b < iv.mpf("1e-9")
    return k, float(e.b)


def label_dict(record, empirical):
    values = (
        [int(n) / record["total_shots"] for n in record["counts"]]
        if empirical
        else record["probabilities"]
    )
    return {
        json.dumps(label): v for label, v in zip(record["labels"], values, strict=True)
    }


def parse(label, bank):
    if bank == 0:
        return "unflagged", label
    return label[0], label[1:]


def records(data):
    output = {}
    shots = data["acquisition"]["starts_per_setting"]
    for name, row in data["acquisition"]["sources"].items():
        own = {}
        for record in row["complete_banks"]:
            assert sum(int(n) for n in record["counts"]) == shots
            item = dict(record, total_shots=shots)
            own[record["bank"], record["Pauli_setting"]] = item
        assert len(own) == 32
        output[name] = own
    return output


def tomography(tapes, name, bank, flag, parity):
    coefficients = []
    for alpha in range(16):
        record = tapes[name][bank, alpha]
        mean = 0.0
        for label, n in zip(record["labels"], record["counts"], strict=True):
            seen, parts = parse(label, bank)
            if seen == flag and len(parts) == 3 and parts[0] == parity:
                mean += parts[1] * parts[2] * int(n) / record["total_shots"]
        coefficients.append(mean / 2)
    return np.einsum("a,aij->ij", coefficients, generate.AXES)


def scalar_count(tapes, name, bank, flag, parity, outcome):
    values = []
    for alpha in range(16):
        record = tapes[name][bank, alpha]
        value = 0.0
        for label, n in zip(record["labels"], record["counts"], strict=True):
            seen, parts = parse(label, bank)
            if seen == flag and parts == [parity, outcome]:
                value += int(n) / record["total_shots"]
        values.append(value)
    return float(np.mean(values))


def scalar_slope(ref, stock, e_ref, e_stock, dominance=2):
    lo = max(0.0, ref - e_ref)
    hi = min(1.0, ref + e_ref)
    other = real_iv(max(0.0, stock - e_stock), min(1.0, stock + e_stock))
    if lo > 0:
        return (other - real_iv(lo, hi)) * (-iv.log(real_iv(lo, hi)))
    if hi == 0:
        return iv.mpf(0)
    cap = 1 / math.e if hi >= 1 / math.e else -hi * math.log(hi)
    return real_iv(-dominance * cap, dominance * cap)


def channel_error(data):
    calibration = json.loads((generate.HERE / "calibration.json").read_text())
    out = []
    for b in (0, 1):
        c = calibration["sectors"][f"-1/{b}"]["spectral_certificate"]
        p = 2.0**-12
        mu = (1 - p) / p / 64
        eps = np.finfo(float).eps / 2
        phase = 16 * eps * max(1, c["eigenvalue_abs_upper"]) * (1 / 64 / p + 0.25)
        # A conservative generic dense-product budget; the source/readout
        # rank is4 and all projections have norm<=1. All clock flags remain.
        arithmetic = 256 * eps * 3840**2
        e = (
            2 * (mu + 0.25) * c["unitary_generator_error_upper"]
            + 32 * c["orthogonality_F_upper"]
            + phase
            + arithmetic
            + 1e-12
        )
        short = (
            2 * 0.25 * c["unitary_generator_error_upper"]
            + 8 * c["orthogonality_F_upper"]
            + 16384 * eps * 3840
            + 1e-12
        )
        out.append(
            {
                "output_head_HS_error_upper": e,
                "short_flag_probability_error_upper": short,
                "matrix_arithmetic": arithmetic,
                "geometric_kernel_library_allowance": 1e-12,
            }
        )
    return out


def cq_slopes(data, tapes, errors, dom):
    sampling = data["acquisition"]["per_frequency_halfwidth"]
    r = dom["source_HS_radius"]
    m = 0.019
    relative = {
        "reference": r / m,
        "ordinary_dephased": r / m,
        "collar_product": (6 * r + 8 * r * r) / m,
    }
    result = {name: iv.mpf(0) for name in NAMES}
    details = []
    for bank, flag in ((0, "unflagged"), (1, "complement")):
        for b in (0, 1):
            ref = tomography(tapes, "reference", bank, flag, b)
            minimum_lower = 0.022 if b == 0 else 0.005
            k, log_round = certified_log(ref, minimum_lower)
            base = errors[b]["output_head_HS_error_upper"]
            tomo = 8 * sampling + 1e-10
            e_ref = (
                base
                + tomo
                + relative["reference"] * (float(np.linalg.norm(ref)) + base + tomo)
            )
            minimum = float(np.linalg.eigvalsh(ref).min())
            assert minimum_lower > e_ref
            e_log = e_ref / (minimum_lower - e_ref) + log_round
            for name in NAMES:
                held = tomography(tapes, name, bank, flag, b)
                d = held - ref
                e_held = (
                    base
                    + tomo
                    + relative[name] * (float(np.linalg.norm(ref)) + base + tomo)
                )
                ed = e_ref + e_held
                central = float(np.trace(d @ k).real)
                width = (
                    ed * float(np.linalg.norm(k))
                    + (float(np.linalg.norm(d, ord="nuc")) + 2 * ed) * e_log
                    + 1e-10
                )
                result[name] += real_iv(central - width, central + width) / 2
                details.append(
                    {
                        "bank": bank,
                        "flag": flag,
                        "parity": b,
                        "stock": name,
                        "head_entropy_slope_center": central,
                        "head_entropy_slope_halfwidth": width,
                        "raw_tomographic_minimum_eigenvalue": minimum,
                        "exact_tomographic_eigenvalue_floor": minimum_lower,
                        "reference_HS_halfwidth": e_ref,
                        "independent_log_numerical_error_upper": log_round,
                    }
                )
            for outcome in ("outside", "overflow"):
                pref = scalar_count(tapes, "reference", bank, flag, b, outcome)
                num = (
                    (2 * base + errors[b]["short_flag_probability_error_upper"])
                    if outcome == "outside"
                    else 1e-30
                )
                er = (
                    num
                    + sampling
                    + relative["reference"] * (pref + num + sampling)
                    + 1e-12
                )
                for name in NAMES:
                    ps = scalar_count(tapes, name, bank, flag, b, outcome)
                    es = (
                        num
                        + sampling
                        + relative[name] * (pref + num + sampling)
                        + 1e-12
                    )
                    result[name] += scalar_slope(pref, ps, er, es) / 2
    # The receiving flag is an outcome, not a selection. Its entire entropy
    # derivative is retained via the input-dominance entropy envelope.
    masses = []
    for alpha in range(16):
        record = tapes["reference"][1, alpha]
        mass = (
            sum(
                int(n)
                for label, n in zip(record["labels"], record["counts"], strict=True)
                if label[0] == "receiving"
            )
            / record["total_shots"]
        )
        masses.append(mass)
    measured = float(np.mean(masses))
    mass = (
        measured
        + 12 * sampling
        + max(x["short_flag_probability_error_upper"] for x in errors)
    )
    mass += relative["reference"] * mass + 1e-12
    entropy = mass * math.log(12 / mass)
    rare = dom["relative_source_direction_bound"] * entropy / 2
    for name in NAMES:
        result[name] += real_iv(-rare, rare)
    return (
        result,
        details,
        {
            "observed_receiving_flag_mass": measured,
            "native_mass_upper": mass,
            "cq_dimension": 12,
            "whole_receiving_entropy_derivative_halfwidth_per_bank_average": rare,
            "principle": "|Tr dR*(-log R)|<=2*S(R)<=2*M*log(12/M); this retains every receiving outcome without logging unstable conditional blocks.",
        },
    )


def classical_slopes(data, tapes, errors, dom):
    sampling = data["acquisition"]["per_frequency_halfwidth"]
    r = dom["source_HS_radius"]
    u = {
        "reference": r / 0.019,
        "ordinary_dephased": r / 0.019,
        "collar_product": (6 * r + 8 * r * r) / 0.019,
    }
    result = {name: iv.mpf(0) for name in NAMES}
    for key, ref in tapes["reference"].items():
        bank, alpha = key
        a, z = divmod(alpha, 4)
        rp = label_dict(ref, True)
        labels = {json.dumps(label): label for label in ref["labels"]}
        for name in NAMES:
            hp = label_dict(tapes[name][key], True)
            assert rp.keys() == hp.keys()
            for label, pref in rp.items():
                _, part = parse(labels[label], bank)
                b = part[0]
                structural = len(part) == 3 and (
                    (a == 0 and part[1] == -1) or (z == 0 and part[2] == -1)
                )
                if structural:
                    assert pref == hp[label] == 0
                    continue
                if len(part) == 3:
                    num = 2 * errors[b]["output_head_HS_error_upper"]
                elif part[1] == "outside":
                    num = (
                        2 * errors[b]["output_head_HS_error_upper"]
                        + errors[b]["short_flag_probability_error_upper"]
                    )
                else:
                    num = 1e-30
                er = num + sampling + u["reference"] * (pref + num + sampling) + 1e-12
                eh = num + sampling + u[name] * (pref + num + sampling) + 1e-12
                result[name] += scalar_slope(pref, hp[label], er, eh) / 32
    return result


def gain_comparison(entropy, q):
    ordinary = entropy["ordinary_dephased"]
    collar = entropy["collar_product"]
    qo = real_iv(*q["ordinary_dephased"])
    qc = real_iv(*q["collar_product"])
    assert not qo.a <= 0 <= qo.b
    gain = ordinary / qo
    prediction = gain * qc
    discrepancy = prediction - collar
    cross = ordinary * qc - collar * qo
    assert not discrepancy.a <= 0 <= discrepancy.b
    return {
        "ordinary_frozen_gain_center": (
            (float(ordinary.a) + float(ordinary.b)) / (float(qo.a) + float(qo.b))
        ),
        "ordinary_calibration_gain_interval": bounds(gain),
        "held_entropy_prediction": bounds(prediction),
        "held_observed_entropy": bounds(collar),
        "held_prediction_minus_observation": bounds(discrepancy),
        "cross_residual": bounds(cross),
        "verdict": "This fixed statistic is excluded as a single-gain first-law source on this complete instrument output.",
    }


def parked_energy_readout(data, tapes, dom):
    """The existing native write gap is1; retain all parity-tagged outcomes."""
    frequencies = data["acquisition"]["per_frequency_halfwidth"]
    means = {}
    for name in ("reference", *NAMES):
        estimates = []
        for (bank, _), record in tapes[name].items():
            value = (
                sum(
                    int(n)
                    for label, n in zip(record["labels"], record["counts"], strict=True)
                    if parse(label, bank)[1][0] == 1
                )
                / record["total_shots"]
            )
            estimates.append(value)
        means[name] = float(np.mean(estimates))
    # Bank0 has6 odd-labelled outcomes, bank1 has12. The32-setting
    # average has error<=9*u for each stock. All misses remain in this sum.
    sampling = 18 * frequencies + 4e-12
    source_error = 2 * dom["source_HS_radius"]
    out = {}
    for name in NAMES:
        measured = means[name] - means["reference"]
        width = sampling + (source_error if name == "ordinary_dephased" else 0)
        out[name] = {
            "measured_energy_contrast": measured,
            "same_preparation_energy_contrast_interval": bounds(
                real_iv(measured - width, measured + width)
            ),
            "simultaneous_count_halfwidth": sampling,
            "source_calibration_halfwidth": (
                source_error if name == "ordinary_dephased" else 0
            ),
        }
    assert abs(out["collar_product"]["measured_energy_contrast"]) <= sampling
    return {
        "observable": "Parked energy E=16*I+P_odd, hence only parity differences enter.",
        "units": "One independently specified native parked reversal-write energy gap; no proper-frame rest-mass, SI or gravitational calibration is inferred.",
        "record_mean_odd_fraction": means,
        "contrasts": out,
        "exact_collar_contrast": 0,
        "exact_reason": "The collar stock is the product of each parity-resolved left marginal and the common normalized right marginal, so it preserves each parity trace. Native flight and both complete banks retain the same parity flag.",
    }


def run():
    iv.dps = 45
    data = json.loads((generate.HERE / "meter.json").read_text())
    assert (
        data["charge"] == -1
        and data["clock_power"] == 12
        and data["flight_appointment"] == 0.25
    )
    dom = exact_source_dominance()
    tapes = records(data)
    errors = channel_error(data)
    cq, detail, rare = cq_slopes(data, tapes, errors, dom)
    classical = classical_slopes(data, tapes, errors, dom)
    qdata = json.loads((HERE / "q_effects.json").read_text())
    qnorm = max(x["source_effect_operator_norm_upper"] for x in qdata["sectors"])
    q = {}
    q_details = {}
    source_trace = math.sqrt(8) * dom["source_HS_radius"]
    # Ordinary dephasing contracts HS norm. The product of marginals has
    # HS source uncertainty <=6*r+8*r^2, and the subtracted reference adds r.
    for name, multiplier in (
        ("ordinary_dephased", 2),
        ("collar_product", 7 + 8 * dom["source_HS_radius"]),
    ):
        row = data["native_error_budget"]["source_contrasts"][name]
        source_error = multiplier * source_trace * qnorm + 1e-11
        q[name] = [
            row["combined_interval"][0] - source_error,
            row["combined_interval"][1] + source_error,
        ]
        q_details[name] = {
            "producer_numerical_halfwidth": row[
                "same_operator_native_numerical_halfwidth"
            ],
            "simultaneous_acquisition_halfwidth": row[
                "simultaneous_sampling_halfwidth"
            ],
            "input_source_calibration_halfwidth": source_error,
            "combined_interval": q[name],
        }
    files = [
        Path(__file__),
        HERE / "REGIONAL_RECORDS_DESIGN.md",
        HERE / "q_effects.json",
        generate.HERE / "meter.json",
        generate.HERE / "calibration.json",
        Path(source.__code__.co_filename),
        Path(front.__file__),
        Path(signed_transfers.__file__),
    ]
    return {
        "scope": "Fixed vacancy launch5, eighty-cell native source, exposure1/4, p2^-12 waiting meter and its complete output records; no proper-ball identification is claimed.",
        "entropy_convention": "Fair bank is an independent conditioned setting. Receiver/complement, parity, accepted head quantum output, outside and overflow are outcomes included in the classical-quantum entropy. Terminal Pauli settings provide independent tomography. The classical pointer entropy is separate.",
        "acquisition": "Reused synthetic source/reference cohorts; no physical laboratory or prospective acquisition is claimed.",
        "source_dominance": dom,
        "numerical_channel_budgets": errors,
        "cq_entropy_slope_intervals": {k: bounds(v) for k, v in cq.items()},
        "classical_entropy_slope_intervals": {
            k: bounds(v) for k, v in classical.items()
        },
        "stable_head_blocks": detail,
        "whole_receiving_outcome_bound": rare,
        "regional_statistic_intervals": q_details,
        "same_preparation_parked_energy": parked_energy_readout(data, tapes, dom),
        "cq_comparison": gain_comparison(cq, q),
        "classical_comparison": gain_comparison(classical, q),
        "numerical_assumptions": "Inherited certified dyadic spectral error, IEEE binary64 basic arithmetic, and geometric-kernel absolute library error<=1e-12. No exact spectral-gap assumption.",
        "what_is_not_inferred": "The result rejects this entropy-source representation only. It does not reject general overlap stress, add native-energy/conservation premises, or withhold the complete spherical Einstein chain.",
        "source_hashes": {
            str(p.relative_to(ROOT)): hashlib.sha256(p.read_bytes()).hexdigest()
            for p in files
        },
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    result = run()
    path = HERE / "regional_records.json"
    if args.write:
        path.write_text(json.dumps(result, indent=2) + "\n")
    else:
        old = json.loads(path.read_text())
        assert old["source_hashes"] == result["source_hashes"]
        assert (
            old["cq_comparison"] == result["cq_comparison"]
            and old["classical_comparison"] == result["classical_comparison"]
        )
    print(
        json.dumps(
            {
                k: result[k]
                for k in (
                    "cq_entropy_slope_intervals",
                    "classical_entropy_slope_intervals",
                    "cq_comparison",
                    "classical_comparison",
                )
            },
            indent=2,
        )
    )
    print(
        "Same-channel first-law source comparison verified with all outcomes and propagated errors"
    )


if __name__ == "__main__":
    main()
