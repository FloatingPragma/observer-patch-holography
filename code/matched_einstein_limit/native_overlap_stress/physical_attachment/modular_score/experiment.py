"""Independent reference-only modular scoring of native complete records."""

import argparse
import copy
import hashlib
import json
import math
from pathlib import Path

import numpy as np
import sympy as sp
from mpmath import iv
from scipy import sparse

from matched_einstein_limit.native_common_geometry.metric_test import generate, meter
from matched_einstein_limit.native_overlap_stress.measure import source
from matched_einstein_limit.native_overlap_stress.physical_attachment import (
    regional_records as prior,
)
from matched_einstein_limit.native_overlap_stress.spectral_certificate import certify
from matched_einstein_limit.source_implication.directional_stress.translation.measure import (
    blank_h,
)

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[4]
SHOTS = 2**56
ARMS = {
    "reference": (0.0, 0.0),
    "ordinary_dephased": (1.0, 0.0),
    "collar_product": (0.0, 1.0),
    "mixed_quarter": (0.25, 0.5),
    "mixed_three_quarters": (0.75, 0.25),
}
U = math.sqrt(math.log(2 * 6 * len(ARMS) * 16 * 36 / 0.01) / (2 * SHOTS))


def finite_basis_proof():
    """Exact16-coordinate Hermitian resolution, not a numerical fit."""
    p = [
        sp.eye(2),
        sp.Matrix([[0, 1], [1, 0]]),
        sp.Matrix([[0, -sp.I], [sp.I, 0]]),
        sp.diag(1, -1),
    ]
    axes = [sp.kronecker_product(a, b) / 2 for a in p for b in p]
    np.testing.assert_array_equal(
        generate.AXES, np.array([np.array(a, dtype=complex) for a in axes])
    )
    assert all(
        sp.trace(a * b) == int(i == j)
        for i, a in enumerate(axes)
        for j, b in enumerate(axes)
    )
    for i in range(4):
        for j in range(4):
            unit = sp.zeros(4)
            unit[i, j] = 1
            assert sum((sp.trace(a * unit) * a for a in axes), sp.zeros(4)) == unit
    return {
        "exact_complex_matrix_coordinates": 16,
        "identity": "K=sum_a Tr(K*A_a)*A_a, A_a=Pauli_a_left tensor Pauli_a_right /2",
        "outcome_score": "8*Tr(K*A_a)*s*t for a uniformly selected one of16 settings and a fair bank",
        "directional_identity": "The mean score difference is (1/2)*sum_bank Tr(K_bank*(R_stock-R_ref)); the independently selected setting and bank are conditioned on.",
        "energy_blindness": "For any function f of16*I+P_odd, the collar/reference expectation difference is exactly0 because both parity traces agree.",
    }


def source_rows(base):
    out = {}
    for name, (o, c) in ARMS.items():
        assert o >= 0 and c >= 0 and o + c <= 1
        row = copy.deepcopy(base["reference"])
        for b in ("0", "1"):
            for flag in ("unflagged", "receiving", "complement"):
                for key in ("branch_mass", "cutoff_probability"):
                    row[b][flag][key] = sum(
                        w * base[n][b][flag][key]
                        for n, w in (
                            ("reference", 1 - o - c),
                            ("ordinary_dephased", o),
                            ("collar_product", c),
                        )
                    )
                a = sum(
                    w * generate.decode(base[n][b][flag]["final_head_density"])
                    for n, w in (
                        ("reference", 1 - o - c),
                        ("ordinary_dephased", o),
                        ("collar_product", c),
                    )
                )
                row[b][flag]["final_head_density"] = generate.encode(a)
        out[name] = row
    return out


def acquire(rows, seed):
    rng = np.random.default_rng(seed)
    out = {}
    for name, row in rows.items():
        all_records = []
        tail = (
            row["0"]["unflagged"]["cutoff_probability"]
            / row["0"]["unflagged"]["branch_mass"]
        )
        for bank in (0, 1):
            for alpha in range(16):
                flags = ("unflagged",) if bank == 0 else ("receiving", "complement")
                pp, ll = [], []
                for flag in flags:
                    p, labels = meter.probabilities(row, alpha, flag, tail)
                    pp.extend(p)
                    ll.extend(labels if bank == 0 else [[flag, *a] for a in labels])
                p = np.asarray(pp)
                before = float(p.sum())
                assert abs(before - 1) < 2e-12
                index = max(
                    (j for j, label in enumerate(ll) if label[-1] == "outside"),
                    key=lambda j: p[j],
                )
                p[index] += 1 - before
                assert p.min() >= 0
                count = rng.multinomial(SHOTS, p)
                assert sum(map(int, count)) == SHOTS
                assert np.max(abs(count.astype(float) / SHOTS - p)) <= U
                all_records.append(
                    dict(
                        bank=bank,
                        Pauli_setting=alpha,
                        labels=ll,
                        probabilities=p.tolist(),
                        counts=count.tolist(),
                        outside_complement_correction=1 - before,
                    )
                )
        out[name] = dict(complete_banks=all_records)
    return dict(
        acquisition=dict(
            starts_per_setting=SHOTS,
            per_frequency_halfwidth=U,
            simultaneous_coverage=0.99,
            seed=seed,
            sources=out,
        )
    )


def blank_rows():
    board = generate.compact.station.iso.pairing.formation.federation(1)
    whole = blank_h(board, -1)
    twice = whole[::4, ::4].tocsr()
    assert (
        whole - sparse.kron(twice, sparse.eye(4), format="csr")
    ).count_nonzero() == 0
    assert np.array_equal(twice.data, twice.data.astype(np.int64))
    e, v = np.linalg.eigh(twice.toarray().astype(float))
    energy, vectors, certificate = certify(twice, e / 2, v)
    kernel, _, tail, _ = generate.geometric_kernel(energy, 12)
    wave = np.exp(-0.25j * energy) * vectors[5]
    r_wave = vectors[36:48].T @ (vectors[36:48] @ wave)
    branches = {}
    for flag, w in (
        ("unflagged", wave),
        ("receiving", r_wave),
        ("complement", wave - r_wave),
    ):
        head = float(
            (
                vectors[5]
                @ ((w[:, None] * w.conj()[None, :]) * kernel.conj())
                @ vectors[5]
            ).real
        )
        mass = float(np.vdot(w, w).real)
        assert 0 < head < mass
        branches[flag] = [head, mass]
    x, _, _ = source()
    left = np.trace(x.reshape(2, 2, 2, 2, 2), axis1=2, axis2=4)
    right = np.trace(x.sum(axis=0).reshape(2, 2, 2, 2), axis1=0, axis2=2)
    stocks = dict(
        reference=x,
        ordinary_dephased=np.stack([x.sum(axis=0) / 2] * 2),
        collar_product=np.stack([np.kron(a, right) for a in left]),
    )
    rows = {}
    for name, stock in stocks.items():
        row = {}
        for b in (0, 1):
            own = {}
            for flag, (head, mass) in branches.items():
                own[flag] = dict(
                    final_head_density=generate.encode(head * stock[b]),
                    branch_mass=mass * float(np.trace(stock[b]).real),
                    cutoff_probability=tail * mass * float(np.trace(stock[b]).real),
                )
            row[str(b)] = own
        rows[name] = row
    return rows, dict(
        spectral_certificate=certificate,
        branches=branches,
        twice_generator_dimension=960,
        physical_H_normalization="exact integer excitation generator /2",
        tail=tail,
    )


def errors_for_blank(certificate):
    c = certificate["spectral_certificate"]
    # certify takes2H, and returns the physical-H generator perturbation.
    p = 2.0**-12
    mu = (1 - p) / (64 * p)
    u = np.finfo(float).eps / 2
    arithmetic = 256 * u * 960**2
    phase = 16 * u * max(1, c["eigenvalue_abs_upper"]) * (1 / 64 / p + 0.25)
    value = (
        2 * (mu + 0.25) * c["unitary_generator_error_upper"]
        + 32 * c["orthogonality_F_upper"]
        + phase
        + arithmetic
        + 1e-12
    )
    short = (
        0.5 * c["unitary_generator_error_upper"]
        + 8 * c["orthogonality_F_upper"]
        + 16384 * u * 960
        + 1e-12
    )
    return [
        dict(
            output_head_HS_error_upper=value,
            short_flag_probability_error_upper=short,
            matrix_arithmetic=arithmetic,
            geometric_kernel_library_allowance=1e-12,
        )
    ] * 2


def relative_uncertainty(dom, name):
    r = dom["source_HS_radius"]
    o, c = ARMS[name]
    return ((1 - c) * r + c * (6 * r + 8 * r * r)) / 0.019


def calibrate(data, errors, dom):
    tapes = prior.records(data)
    specs = {}
    for bank, flag in ((0, "unflagged"), (1, "complement")):
        for b in (0, 1):
            ref = prior.tomography(tapes, "reference", bank, flag, b)
            minimum = 2.0 ** math.floor(math.log2(float(np.linalg.eigvalsh(ref).min())))
            k, log_round = prior.certified_log(ref, minimum)
            base = errors[b]["output_head_HS_error_upper"]
            tomo = 8 * U + 1e-10
            er = (
                base
                + tomo
                + relative_uncertainty(dom, "reference")
                * (float(np.linalg.norm(ref)) + base + tomo)
            )
            assert minimum > er
            elog = er / (minimum - er) + log_round
            mass = float(np.trace(ref).real)
            emass = 2 * er / (mass - 2 * er)
            cond = k + math.log(mass) * np.eye(4)
            coefficients = np.einsum("aij,ji->a", generate.AXES, cond).real
            joint_coeff = coefficients.copy()
            for alpha in range(16):
                a, z = divmod(alpha, 4)
                if not a or not z:
                    joint_coeff[alpha] = 0
            joint = np.einsum("a,aij->ij", joint_coeff, generate.AXES)
            outside = prior.scalar_count(tapes, "reference", bank, flag, b, "outside")
            outside_num = 2 * base + errors[b]["short_flag_probability_error_upper"]
            outside_error = (
                outside_num
                + U
                + relative_uncertainty(dom, "reference") * (outside + outside_num + U)
                + 1e-12
            )
            assert outside > outside_error
            specs[bank, b] = dict(
                flag=flag,
                K=k,
                conditional=cond,
                joint=joint,
                coefficients=coefficients,
                log_error=elog,
                mass_log_error=emass,
                mass=mass,
                outside=outside,
                outside_log_error=outside_error / (outside - outside_error),
                exact_head_floor=minimum,
                scalar_outside_numerical_error=outside_num,
            )
    return specs


def score_vectors(record, specs):
    bank, alpha = record["bank"], record["Pauli_setting"]
    values = {name: [] for name in ("total", "conditional", "joint", "sector")}
    a, z = divmod(alpha, 4)
    for label in record["labels"]:
        flag, part = prior.parse(label, bank)
        b = part[0]
        cond = joint = sector = 0.0
        if flag != "receiving":
            own = specs[bank, b]
            if len(part) == 3:
                cond = 8 * own["coefficients"][alpha] * part[1] * part[2]
                joint = cond if a and z else 0.0
                sector = -math.log(own["mass"])
            elif part[1] == "outside":
                sector = -math.log(own["outside"])
        for name, value in (
            ("total", cond + sector),
            ("conditional", cond),
            ("joint", joint),
            ("sector", sector),
        ):
            values[name].append(value)
    return {name: np.asarray(value) for name, value in values.items()}


def receiving_envelope(data, errors, dom):
    tapes = prior.records(data)
    means = []
    for alpha in range(16):
        row = tapes["reference"][1, alpha]
        means.append(
            sum(
                int(n)
                for label, n in zip(row["labels"], row["counts"], strict=True)
                if label[0] == "receiving"
            )
            / SHOTS
        )
    mass = (
        float(np.mean(means))
        + 12 * U
        + max(x["short_flag_probability_error_upper"] for x in errors)
    )
    mass *= 1 + relative_uncertainty(dom, "reference")
    mass += 1e-12
    return mass * math.log(12 / mass) + 2 * math.exp(-64) * math.log(
        4 / math.exp(-64)
    ), mass


def measure_scores(data, rows, specs, errors, dom, envelope):
    tapes = prior.records(data)
    result = {}
    for name in ARMS:
        own = {}
        for component in ("total", "conditional", "joint", "sector"):
            observed = expected = sample = 0.0
            for key, record in tapes[name].items():
                ref = tapes["reference"][key]
                assert record["labels"] == ref["labels"]
                score = score_vectors(record, specs)[component]
                observed += (
                    float(
                        score
                        @ (
                            np.asarray(record["counts"], float)
                            - np.asarray(ref["counts"], float)
                        )
                        / SHOTS
                    )
                    / 32
                )
                expected += (
                    float(
                        score
                        @ (
                            np.asarray(record["probabilities"])
                            - np.asarray(ref["probabilities"])
                        )
                    )
                    / 32
                )
                sample += 2 * U * float(np.sum(abs(score))) / 32
            numerical = calibration = 0.0
            if name != "reference":
                for (bank, b), spec in specs.items():
                    flag = spec["flag"]
                    rr = generate.decode(
                        rows["reference"][str(b)][flag]["final_head_density"]
                    )
                    hh = generate.decode(rows[name][str(b)][flag]["final_head_density"])
                    d = hh - rr
                    base = errors[b]["output_head_HS_error_upper"]
                    er = base + relative_uncertainty(dom, "reference") * (
                        float(np.linalg.norm(rr)) + base
                    )
                    eh = base + relative_uncertainty(dom, name) * (
                        float(np.linalg.norm(rr)) + base
                    )
                    ed = er + eh
                    matrix = {
                        "total": spec["K"],
                        "conditional": spec["conditional"],
                        "joint": spec["joint"],
                        "sector": -math.log(spec["mass"]) * np.eye(4),
                    }[component]
                    ek = {
                        "total": spec["log_error"],
                        "conditional": spec["log_error"] + spec["mass_log_error"],
                        "joint": 2 * spec["log_error"],
                        "sector": spec["mass_log_error"],
                    }[component]
                    numerical += ed * float(np.linalg.norm(matrix)) / 2
                    calibration += (
                        (float(np.linalg.norm(d, ord="nuc")) + 2 * ed) * ek / 2
                    )
                    if component in ("total", "sector"):

                        def outside(row):
                            z = row[str(b)][flag]
                            return (
                                z["branch_mass"]
                                - np.trace(
                                    generate.decode(z["final_head_density"])
                                ).real
                                - z["cutoff_probability"]
                            )

                        pref = float(outside(rows["reference"]))
                        pd = float(outside(rows[name]) - pref)
                        num = spec["scalar_outside_numerical_error"]
                        per = num + relative_uncertainty(dom, "reference") * (
                            pref + num
                        )
                        peh = num + relative_uncertainty(dom, name) * (pref + num)
                        numerical += (per + peh) * abs(math.log(spec["outside"])) / 2
                        calibration += (
                            (abs(pd) + per + peh) * spec["outside_log_error"] / 2
                        )
            score_width = sample + numerical + 1e-10
            source_width = (
                score_width
                + calibration
                + (envelope if component == "total" and name != "reference" else 0)
            )
            own[component] = dict(
                measured_contrast=observed,
                nominal_expectation=expected,
                simultaneous_count_halfwidth=sample,
                native_numerical_and_source_halfwidth=numerical,
                reference_log_calibration_halfwidth=calibration,
                score_observable_interval=prior.bounds(
                    iv.mpf([observed - score_width, observed + score_width])
                ),
                native_entropy_component_interval=prior.bounds(
                    iv.mpf([observed - source_width, observed + source_width])
                ),
                complete_receiving_and_overflow_halfwidth=envelope
                if component == "total" and name != "reference"
                else 0,
            )
        result[name] = own
    return result


def independent_entropy(data, errors, dom):
    tapes = prior.records(data)
    specs = calibrate(data, errors, dom)
    envelope, _ = receiving_envelope(data, errors, dom)
    out = {}
    for name in ARMS:
        if name == "reference":
            continue
        value = iv.mpf(0)
        for (bank, b), spec in specs.items():
            flag = spec["flag"]
            ref = prior.tomography(tapes, "reference", bank, flag, b)
            held = prior.tomography(tapes, name, bank, flag, b)
            base = errors[b]["output_head_HS_error_upper"]
            tomo = 8 * U + 1e-10
            er = (
                base
                + tomo
                + relative_uncertainty(dom, "reference")
                * (float(np.linalg.norm(ref)) + base + tomo)
            )
            eh = (
                base
                + tomo
                + relative_uncertainty(dom, name)
                * (float(np.linalg.norm(ref)) + base + tomo)
            )
            ed = er + eh
            d = held - ref
            central = float(np.trace(d @ spec["K"]).real)
            width = (
                ed * float(np.linalg.norm(spec["K"]))
                + (float(np.linalg.norm(d, ord="nuc")) + 2 * ed) * spec["log_error"]
                + 1e-10
            )
            value += iv.mpf([central - width, central + width]) / 2
            pref = prior.scalar_count(tapes, "reference", bank, flag, b, "outside")
            ps = prior.scalar_count(tapes, name, bank, flag, b, "outside")
            num = spec["scalar_outside_numerical_error"]
            e_ref = (
                num
                + U
                + relative_uncertainty(dom, "reference") * (pref + num + U)
                + 1e-12
            )
            e_stock = (
                num + U + relative_uncertainty(dom, name) * (pref + num + U) + 1e-12
            )
            value += prior.scalar_slope(pref, ps, e_ref, e_stock) / 2
        out[name] = prior.bounds(value + iv.mpf([-envelope, envelope]))
    return out


def closed_interval_intersects(a, b):
    return max(a[0], b[0]) <= min(a[1], b[1])


def hash_file(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def run():
    iv.dps = 45
    native = json.loads((meter.HERE / "meter.json").read_text())
    dom = prior.exact_source_dominance()
    active_rows = source_rows(native["sources"])
    base_errors = prior.channel_error(native)
    blank_base, blank_certificate = blank_rows()
    blank = source_rows(blank_base)
    blank_errors = errors_for_blank(blank_certificate)
    active_cal = acquire({"reference": active_rows["reference"]}, 810761)
    blank_cal = acquire({"reference": blank["reference"]}, 810769)
    specs = calibrate(active_cal, base_errors, dom)
    blank_specs = calibrate(blank_cal, blank_errors, dom)
    envelope, mass = receiving_envelope(active_cal, base_errors, dom)
    blank_envelope, blank_mass = receiving_envelope(blank_cal, blank_errors, dom)
    # Scores and uncertainty rules are frozen before any held/validation draw.
    active_test = acquire(active_rows, 810763)
    active_validation = acquire(active_rows, 810779)
    blank_test = acquire(blank, 810773)
    blank_validation = acquire(blank, 810781)
    active = measure_scores(active_test, active_rows, specs, base_errors, dom, envelope)
    changed = measure_scores(blank_test, blank, specs, blank_errors, dom, envelope)
    recalibrated = measure_scores(
        blank_test, blank, blank_specs, blank_errors, dom, blank_envelope
    )
    entropy = independent_entropy(active_validation, base_errors, dom)
    blank_entropy = independent_entropy(blank_validation, blank_errors, dom)
    for name in entropy:
        assert closed_interval_intersects(
            active[name]["total"]["native_entropy_component_interval"], entropy[name]
        )
        assert closed_interval_intersects(
            recalibrated[name]["total"]["native_entropy_component_interval"],
            blank_entropy[name],
        )
    assert active["collar_product"]["joint"]["native_entropy_component_interval"][0] > 0
    assert active["collar_product"]["total"]["native_entropy_component_interval"][0] > 0
    discrepancy = {}
    for name in blank_entropy:
        predicted = changed[name]["total"]["score_observable_interval"]
        actual = blank_entropy[name]
        discrepancy[name] = [predicted[0] - actual[1], predicted[1] - actual[0]]
    assert (
        discrepancy["ordinary_dephased"][0] <= 0 <= discrepancy["ordinary_dephased"][1]
    )
    assert all(
        discrepancy[name][1] < 0
        for name in ("collar_product", "mixed_quarter", "mixed_three_quarters")
    )
    renormalization = iv.mpf(blank_entropy["ordinary_dephased"]) / iv.mpf(
        changed["ordinary_dephased"]["total"]["score_observable_interval"]
    )
    held_prediction = renormalization * iv.mpf(
        changed["collar_product"]["total"]["score_observable_interval"]
    )
    held_error = held_prediction - iv.mpf(blank_entropy["collar_product"])
    assert held_error.b < 0
    # On the changed law these are measurements of the frozen active score,
    # not certified derivatives of the different blank-reference entropy.
    for components in changed.values():
        for row in components.values():
            for key in (
                "native_entropy_component_interval",
                "reference_log_calibration_halfwidth",
                "complete_receiving_and_overflow_halfwidth",
            ):
                row.pop(key)
    files = [
        Path(__file__),
        HERE / "DESIGN.md",
        Path(prior.__file__),
        Path(meter.__file__),
        meter.HERE / "meter.json",
        meter.HERE / "calibration.json",
        Path(blank_h.__code__.co_filename),
        Path(source.__code__.co_filename),
        Path(generate.__file__),
        Path(certify.__code__.co_filename),
        Path(prior.front.__file__),
        ROOT
        / "code/matched_einstein_limit/source_implication/full_algebra/results.json",
        ROOT / "code/matched_einstein_limit/source_implication/signed_transfers.json",
    ]

    def encode_specs(value):
        return {
            f"{bank}/{b}": {
                key: generate.encode(item) if isinstance(item, np.ndarray) else item
                for key, item in spec.items()
            }
            for (bank, b), spec in value.items()
        }

    receipts = dict(
        active_calibration=active_cal,
        active_test=active_test,
        active_validation=active_validation,
        blank_calibration=blank_cal,
        blank_test=blank_test,
        blank_validation=blank_validation,
    )
    result = dict(
        scope="Same80-cell native source, vacancy, launch5, exposure1/4, p2^-12 waiting instrument; fair bank and terminal Pauli settings are conditioned independent choices, flags and misses are outcomes.",
        theorem=finite_basis_proof(),
        calibration="Reference-only fresh quantum output logs. No ordinary gain or held source direction enters the scores.",
        acquisition=dict(
            shots_per_setting=SHOTS,
            simultaneous_coverage=0.99,
            per_frequency_halfwidth=U,
            provenance="Synthetic independent cohorts from computed native output laws; no physical or prospective acquisition claimed.",
        ),
        active_reference_scores=encode_specs(specs),
        blank_reference_scores=encode_specs(blank_specs),
        active=active,
        independent_entropy_intervals=entropy,
        changed_law=dict(
            description="Same source and carrier, with marked flight contacts made blank; both head coins are spectators during interrogation.",
            frozen_score_scope="The active-reference operator is only a held observable here; its score interval does not certify the blank-reference entropy derivative.",
            certificate=blank_certificate,
            frozen_active_score=changed,
            independent_entropy_intervals=blank_entropy,
            recalibrated_blank_score=recalibrated,
            frozen_active_prediction_minus_fresh_entropy=discrepancy,
            ordinary_only_renormalization=dict(
                gain_interval=prior.bounds(renormalization),
                held_prediction=prior.bounds(held_prediction),
                held_prediction_minus_entropy=prior.bounds(held_error),
            ),
        ),
        whole_receiving_branch=dict(
            active_reference_mass_upper=mass,
            active_complete_entropy_halfwidth=envelope,
            blank_reference_mass_upper=blank_mass,
            blank_complete_entropy_halfwidth=blank_envelope,
        ),
        energy=prior.parked_energy_readout(
            active_test, prior.records(active_test), dom
        ),
        native_error_budgets=dict(active=base_errors, blank=blank_errors),
        geometry_scope="The original input-head radar stationary theorem is not transferred to this output entropy. No proper-ball stress or common-curvature identification is supplied by this score identity.",
        source_hashes={str(p.relative_to(ROOT)): hash_file(p) for p in files},
    )
    return result, receipts


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    result, tapes = run()
    if args.write:
        (HERE / "results.json").write_text(
            json.dumps(result, indent=2, allow_nan=False) + "\n"
        )
        (HERE / "records.json").write_text(
            json.dumps(tapes, indent=2, allow_nan=False) + "\n"
        )
    else:
        saved = json.loads((HERE / "results.json").read_text())
        old = json.loads((HERE / "records.json").read_text())
        assert saved == result and old == tapes
    print(
        json.dumps(
            {
                "active_collar_total": result["active"]["collar_product"]["total"],
                "active_collar_joint": result["active"]["collar_product"]["joint"],
                "active_collar_sector": result["active"]["collar_product"]["sector"],
                "changed_law_frozen_score_discrepancy": result["changed_law"][
                    "frozen_active_prediction_minus_fresh_entropy"
                ],
                "energy": result["energy"],
            },
            indent=2,
        )
    )
    print(
        "Independent modular-score construction and held complete-record comparisons verified"
    )


if __name__ == "__main__":
    main()
