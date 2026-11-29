"""Ordinary-only calibration and held tests for the uniform native action class."""

import argparse
import hashlib
import itertools
import json
import math
from pathlib import Path

import numpy as np
import sympy as sp
from mpmath import iv

from . import experiment as work

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[4]
EPSILON = 1e-4
SHOTS = 2**68
SAMPLING = math.sqrt(math.log(2 * 28 / 0.01) / (2 * SHOTS))


def endpoints(x):
    return float(x.a), float(x.b)


def portable(x):
    if x.a == 0 and x.b == 0:
        return iv.mpf(0)
    return iv.mpf(
        [math.nextafter(float(x.a), -math.inf), math.nextafter(float(x.b), math.inf)]
    )


def upper(x):
    return math.nextafter(float(x.b) + 1e-14 * max(1, abs(float(x.b))), math.inf)


def band(center, width):
    return center + iv.mpf([-width, width])


def l1_bound(direction):
    return sum(2 * work.local.norm_f(d) for d in direction)


def controls():
    axes = work.axes()
    result = [("parity_energy", [-sp.eye(4) / 4, sp.eye(4) / 4])]
    for b in (0, 1):
        for a in (1, 2, 3, 4, 8, 12):
            own = [sp.zeros(4), sp.zeros(4)]
            own[b] = axes[a]
            result.append((f"parity{b}_one_head_axis{a}", own))
    return result


def score_bound(source):
    limit = 0.0
    for spec in source["active_reference_scores"].values():
        coefficients = work.generate.decode(spec["coefficients"]).real
        for c in coefficients:
            for sign in (-1, 1):
                limit = max(limit, abs(-math.log(spec["mass"]) + 8 * c * sign))
        limit = max(limit, abs(math.log(spec["outside"])))
    return 2.0 ** math.ceil(math.log2(limit))


def semantic_error(source, direction, rare):
    norm = upper(l1_bound(direction))
    logerror = max(
        max(s["log_error"], s["outside_log_error"])
        for s in source["active_reference_scores"].values()
    )
    receiving = sum(
        row["source_operator_norm_entropy_coefficient"]
        * float(max(abs(v) for v in d.eigenvals()))
        for row, d in zip(rare["sectors"], direction, strict=True)
    )
    return (
        norm * logerror
        + receiving
        + rare["overflow_per_source_trace_norm_upper"] * norm
        + 1e-10
    )


def binary_read(name, direction, x, score, meta, bound):
    means = []
    records = []
    for sign in (-1, 1):
        state = [
            np.array(a + sp.Rational(str(sign * EPSILON)) * d, dtype=complex)
            for a, d in zip(x, direction, strict=True)
        ]
        assert min(np.linalg.eigvalsh(a).min() for a in state) > 0.018
        mean = sum(np.trace(m @ rho).real for m, rho in zip(score, state, strict=True))
        p = (1 + mean / bound) / 2
        assert 0 < p < 1
        seed = int(
            hashlib.sha256(f"ordinary-uniform/{name}/{sign}".encode()).hexdigest()[:8],
            16,
        )
        rng = np.random.default_rng(seed)
        count = sum(int(rng.binomial(2**62, p)) for _ in range(SHOTS // 2**62))
        assert abs(count / SHOTS - p) <= SAMPLING
        means.append(count / SHOTS)
        records.append(
            dict(
                source_sign=sign, score_plus=count, score_minus=SHOTS - count, seed=seed
            )
        )
    estimate = bound * (means[1] - means[0]) / EPSILON
    sample = 2 * bound * SAMPLING / EPSILON
    native = sum(
        row["source_effect_operator_error_upper"] * upper(2 * work.local.norm_f(d))
        for row, d in zip(meta["sectors"], direction, strict=True)
    )
    return dict(
        estimate=estimate,
        sampling_halfwidth=sample,
        native_operator_halfwidth=native,
        interval=work.prior.bounds(
            iv.mpf(
                [estimate - sample - native - 1e-10, estimate + sample + native + 1e-10]
            )
        ),
        records=records,
    )


def volume_pair(volume, direction):
    axes = work.axes()
    values = [iv.mpf(v) for v in volume["derivative_intervals"]]
    result = work.local.rational_iv(sp.trace(direction[1])) * values[0]
    for b in (0, 1):
        for a in range(1, 16):
            result += (
                work.local.rational_iv(work.local.trace_pair(axes[a], direction[b]))
                * values[1 + 15 * b + a - 1]
            )
    return result


def coefficient_box(matrix, y, chosen):
    dimension = len(chosen)
    middle = sp.Matrix(
        [
            [
                sp.Rational((float(matrix[i][j].a) + float(matrix[i][j].b)) / 2)
                for j in range(dimension)
            ]
            for i in chosen
        ]
    )
    inverse = middle.inv()
    radius = np.array(
        [
            [
                max(
                    abs(float(matrix[i][j].a) - float(middle[k, j])),
                    abs(float(matrix[i][j].b) - float(middle[k, j])),
                )
                + 1e-15
                for j in range(dimension)
            ]
            for k, i in enumerate(chosen)
        ]
    )
    inv_abs = np.asarray(inverse.applyfunc(abs), dtype=float)
    q = float(np.max(np.sum(inv_abs @ radius, axis=1))) + 1e-12
    assert q < 0.1
    initial = [
        sum(
            work.local.rational_iv(inverse[i, j]) * y[chosen[j]]
            for j in range(dimension)
        )
        for i in range(dimension)
    ]
    cap = max(upper(abs(v)) for v in initial) / (1 - q)
    correction = q * cap + 1e-12
    return [band(v, correction) for v in initial], dict(
        neumann_norm_upper=q, coefficient_repair_halfwidth=correction
    )


def fixed_material_models(effects, x, r, source):
    allx = sum(x, sp.zeros(4))
    ordinary = [allx / 2 - a for a in x]
    right = work.local.partial(allx, False)
    collar = [sp.kronecker_product(work.local.partial(a, True), right) - a for a in x]
    parked = [sp.zeros(4), sp.eye(4)]
    contact = effects["all_contacts"]
    models = {
        "all_contacts": contact,
        "contacts_plus_parked": [a + b for a, b in zip(contact, parked, strict=True)],
        "total_action_plus_parked": [
            sp.Rational(69, 2) * sp.eye(4) + p for p in parked
        ],
    }
    result = {}
    ordinary_entropy = iv.mpf(
        source["active"]["ordinary_dephased"]["total"][
            "native_entropy_component_interval"
        ]
    )
    held_entropy = iv.mpf(
        source["active"]["collar_product"]["total"]["native_entropy_component_interval"]
    )
    for name, e in models.items():
        f = [(e[1] - e[0]) / 2, (e[0] - e[1]) / 2]
        eo = upper(work.local.rational_iv(r) * work.local.norm_f(sp.diag(*f)))
        projection = work.local.visible_collar(e)
        ec = (
            upper(
                work.local.rational_iv(7 * r + 8 * r * r)
                * work.local.norm_f(sp.diag(*projection))
            )
            if any(p != sp.zeros(4) for p in projection)
            else 0.0
        )
        wo = portable(band(work.local.rational_iv(work.pair(e, ordinary)), eo))
        wc = portable(band(work.local.rational_iv(work.pair(e, collar)), ec))
        gain = ordinary_entropy / wo
        prediction = gain * wc
        error = prediction - held_entropy
        assert error.b < 0
        result[name] = dict(
            ordinary_work_interval=list(endpoints(wo)),
            held_work_interval=list(endpoints(wc)),
            ordinary_only_gain=work.prior.bounds(gain),
            held_entropy_prediction=work.prior.bounds(prediction),
            prediction_minus_observation=work.prior.bounds(error),
        )
    return result


def evaluate_case(
    matrix,
    directions,
    names,
    x,
    score,
    meta,
    source,
    bound,
    collar_hold,
    collar_target,
    allow_entropy,
    rare,
):
    dimension = len(matrix[0])
    mids = np.array([[(float(v.a) + float(v.b)) / 2 for v in row] for row in matrix])
    scale = np.max(abs(mids), axis=0)
    normalized = mids / scale
    chosen = max(
        itertools.combinations(range(len(matrix)), dimension),
        key=lambda rows: abs(np.linalg.det(normalized[list(rows)])),
    )
    acquisitions = {}
    ys = {}
    # Selection uses only the independently specified work/volume instruments.
    for i in chosen:
        acquisitions[i] = binary_read(names[i], directions[i], x, score, meta, bound)
        yy = iv.mpf(acquisitions[i]["interval"])
        if allow_entropy:
            yy = band(yy, semantic_error(source, directions[i], rare))
        ys[i] = portable(yy)
    weights, info = coefficient_box(matrix, ys, chosen)
    weights = [portable(w) for w in weights]
    checks = {}
    for i in range(len(matrix)):
        if i in chosen:
            continue
        acquisitions[i] = binary_read(names[i], directions[i], x, score, meta, bound)
        yy = iv.mpf(acquisitions[i]["interval"])
        if allow_entropy:
            yy = band(yy, semantic_error(source, directions[i], rare))
        prediction = sum(v * w for v, w in zip(matrix[i], weights, strict=True))
        residual = yy - prediction
        checks[names[i]] = work.prior.bounds(residual)
    held = sum(v * w for v, w in zip(collar_hold, weights, strict=True))
    discrepancy = held - iv.mpf(collar_target)
    excluded = [name for name, v in checks.items() if v[0] > 0 or v[1] < 0]
    return dict(
        native_column_order=["all_exchange", "site_reference", "parked_parity_energy"]
        + (["registered_volume"] if dimension == 4 else []),
        calibration_controls=[names[i] for i in chosen],
        complete_entropy_semantic_halfwidths={
            names[i]: semantic_error(source, directions[i], rare)
            if allow_entropy
            else 0
            for i in range(len(directions))
        },
        selected_control_column_intervals=[
            [list(endpoints(v)) for v in matrix[i]] for i in chosen
        ],
        selected_control_response_intervals=[list(endpoints(ys[i])) for i in chosen],
        held_native_column_intervals=[list(endpoints(v)) for v in collar_hold],
        response_formula="Sum of coefficient_j times native_column_j. Each coefficient box encloses every combination compatible with the selected ordinary control intervals.",
        coefficient_intervals=[list(endpoints(w)) for w in weights],
        coefficient_certificate=info,
        unused_ordinary_residuals=checks,
        excluded_ordinary_controls=excluded,
        held_collar_prediction=work.prior.bounds(held),
        held_collar_target=collar_target,
        held_prediction_minus_target=work.prior.bounds(discrepancy),
        acquisition={names[i]: acquisitions[i] for i in range(len(matrix))},
    )


def run():
    iv.dps = 60
    stretch, compression = sp.Rational(3, 4), sp.Rational(4, 3)
    assert ((1 - stretch) - (1 - compression)) / (compression - stretch) == 1
    effects, certs = work.exact_actions()
    score, meta = work.score_effects(False)
    source = json.loads((HERE.parent / "modular_score/results.json").read_text())
    volume = json.loads((HERE / "volume.json").read_text())
    rare = json.loads((HERE / "rare.json").read_text())
    assert all(work.hash_file(ROOT / p) == h for p, h in rare["source_hashes"].items())
    assert all(
        work.hash_file(ROOT / p) == h for p, h in volume["source_hashes"].items()
    )
    x, _, _, _, r = work.prior.front.inputs()
    r += sp.Rational("1e-12")
    allx = sum(x, sp.zeros(4))
    right = work.local.partial(allx, False)
    collar = [sp.kronecker_product(work.local.partial(a, True), right) - a for a in x]
    items = controls()
    names = [name for name, _ in items]
    directions = [d for _, d in items]
    action = [effects["exchange"], effects["site"], [sp.zeros(4), sp.eye(4)]]
    matrix = []
    for d in directions:
        row = []
        for j, e in enumerate(action):
            center = work.local.rational_iv(work.pair(e, d))
            operator_error = (
                0
                if j == 2
                else sum(
                    c["full_four_column_operator_error_upper"]
                    * 64
                    * upper(2 * work.local.norm_f(v))
                    for c, v in zip(certs, d, strict=True)
                )
            )
            row.append(band(center, operator_error))
        matrix.append([portable(v) for v in row])
    held = []
    for j, e in enumerate(action):
        center = work.local.rational_iv(work.pair(e, collar))
        error = (
            0
            if j == 2
            else upper(
                work.local.rational_iv(7 * r + 8 * r * r)
                * work.local.norm_f(sp.diag(*work.local.visible_collar(e)))
            )
            + 1e-12
        )
        held.append(portable(band(center, error)))
    extended = [
        row + [portable(volume_pair(volume, d))]
        for row, d in zip(matrix, directions, strict=True)
    ]
    coefficients = [iv.mpf(v) for v in volume["derivative_intervals"]]
    volume_norm = iv.sqrt(
        sum(v * v for v in coefficients[1:]) + 2 * coefficients[0] * coefficients[0]
    )
    held_volume = portable(
        band(
            volume_pair(volume, collar),
            upper(work.local.rational_iv(7 * r + 8 * r * r) * volume_norm),
        )
    )
    target = source["active"]["collar_product"]["total"][
        "native_entropy_component_interval"
    ]
    bound = score_bound(source)
    cases = {}
    for entropy in (False, True):
        label = "complete_entropy" if entropy else "fixed_readable_score"
        cases[label] = dict(
            uniform_action=evaluate_case(
                matrix,
                directions,
                names,
                x,
                score,
                meta,
                source,
                bound,
                held,
                target,
                entropy,
                rare,
            ),
            with_registered_volume=evaluate_case(
                extended,
                directions,
                names,
                x,
                score,
                meta,
                source,
                bound,
                held + [held_volume],
                target,
                entropy,
                rare,
            ),
        )
    # These are the exact rounded premises consumed by UniformWork.lean.
    final_case = cases["complete_entropy"]["with_registered_volume"]
    assert final_case["held_collar_prediction"][1] < 0.029198717
    assert final_case["held_collar_target"][0] > 0.033888257
    paths = [
        Path(__file__),
        HERE / "experiment.py",
        HERE / "score_effects.json",
        HERE / "volume.json",
        HERE / "rare.json",
        HERE.parent / "modular_score/results.json",
    ]
    return dict(
        scope="Ordinary parity and one-head preparation variations on the same eighty-cell source; the collar is withheld from every coefficient calibration.",
        uniform_variation=dict(
            action="H_s=s*B+S, with separately stated parked term held fixed or included explicitly.",
            stretch_scale="3/4",
            compression_scale="4/3",
            exact_mean_work_difference_normalization="7/12",
            readout="Fresh-copy local contact energy means are summed at the fixed quarter-time appointment. The two-sided mean energy difference gives B exactly; no joint two-projective-measurement work distribution is asserted.",
        ),
        cases=cases,
        fixed_material_models=fixed_material_models(effects, x, r, source),
        work_basis=["all exchange", "site reference", "parked parity energy"],
        volume_scope=volume["scope"],
        source_step=EPSILON,
        binary_score_readout=dict(
            bound=bound,
            trials_per_source_sign=SHOTS,
            simultaneous_sampling_coverage=0.99,
            construction="Each trial reads the frozen native complete-record score a and outputs plus with probability(1+a/B)/2. Outside/overflow/receiving zero scores yield fair signs; no trial is postselected. This is a linear-score meter, not the entropy of its binary output.",
            provenance="Synthetic binomial cohorts from the certified native pullback of the established score instrument; no physical acquisition claimed.",
        ),
        comparison_uncertainty="Operator pullback errors, simultaneous count intervals, fixed-point action tails, source uncertainty in the held product direction, and registered-volume source boxes are propagated. Complete-entropy cases additionally allow the full reference-log and rare-output semantic envelope for every calibration/control direction.",
        comparison_coverage="The new ordinary binary-score cohorts have simultaneous0.99 coverage. Combined with the separately frozen reference/held0.99 event, comparisons have coverage>=0.98 by a union bound. Native/action/volume/rare enclosures are deterministic under their declared assumptions.",
        action_column_provenance="Certified native population responses of the declared local seam/site/parked readouts under each source control. This package does not generate an additional action-detector count tape; its new event tapes are the modular sign-reader cohorts.",
        source_hashes={str(p.relative_to(ROOT)): work.hash_file(p) for p in paths},
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    result = run()
    if args.write:
        (HERE / "calibration.json").write_text(
            json.dumps(result, indent=2, allow_nan=False) + "\n"
        )
    else:
        assert json.loads((HERE / "calibration.json").read_text()) == result
    print(
        json.dumps(
            {
                label: {
                    key: {k: v for k, v in row.items() if k != "acquisition"}
                    for key, row in family.items()
                }
                for label, family in result["cases"].items()
            },
            indent=2,
        )
    )
    print("Ordinary-only uniform action/volume coefficient envelopes verified")


if __name__ == "__main__":
    main()
