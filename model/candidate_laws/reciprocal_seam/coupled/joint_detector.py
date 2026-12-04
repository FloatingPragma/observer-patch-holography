"""Finite-count rank bounds for the deposited electric held-code detector."""
import argparse
from decimal import Decimal, localcontext
from fractions import Fraction
import gzip
from io import BytesIO
from hashlib import sha256
import json
from math import ceil, isqrt
from pathlib import Path

import numpy as np

from .. import RELEASE
from ..experiments.neutral_current.native_preparation import TABLE_HASH
from .electric_counts import chart_fit
from .joint_structure import exact_structure, table_probabilities
from .native import HERE, KERNEL_HASH

RUN = HERE.parent / "runs/level202-r3000"
RESULT = HERE / "joint-detector.json"
BASES = HERE / "joint-detector-bases.json"
SOURCE = "3b1c0ee61e84a850c5e3ff64c6fb6b67ade9c8ed"
RH = "26359d2c32e95e5a602e051c6d450006950a0317"
SCHEMA = "oph.reciprocal-seam.coupled.row.electric.v1"
HASHES = {
    "signed-detector-counts.npz": "a69986ec5f8064c5199f7d46bb20cdf9b418180574fc591017bf7b5b896ff078",
    "signed-detector-summary.json": "7c3146d2a161a46232ed1e37c3e68caa32a83ab7a130f6467454d699a5d6dacc",
    "row_schema.json": "2d8fadaf0450d8e3c7b627846568e5c23724dba1d2d1a711c012b301a692bab6",
    "atomic-rechart.json": "5a2c60a59c2ee4142c04240a2e927866aea42b4ca4a4d26ba7269ae73d427fd5",
    "level202-central.json": "6ea91b500afc1bf5de4e500394901edd3da183e454c4e3d82beee92bded4b037",
    "manifest.json": "4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47",
    "tables.bin": TABLE_HASH,
    "coupled_run.cpp": KERNEL_HASH,
    "joint-detector-bases.json": "91374ca745dfaf7621e7db82dcad2ba1aa8cdcf6075b5872e44200ea2016d998",
    "rows.u8": "ac7fd5a465c7db7dba96cd9bba65faa86b1dd4cee0568c6dfcdf692f71af6317",
}
RATE_SCALE = 10**12
DIRECTION_SCALE = 10**9
BASELINE_ALPHA = Fraction(1, 100)
PROJECTION_ALPHA = Fraction(1, 100)


def checked(name, blob):
    if sha256(blob).hexdigest() != HASHES[name]:
        raise ValueError(f"{name} SHA-256 differs from the release binding")
    return blob


def validate_counts(counts, shape):
    if (counts.shape != shape or counts.dtype.kind not in "iu" or np.any(counts < 0)
            or np.any(counts[..., 1:] > counts[..., :1])):
        raise ValueError("Malformed detector counts")


def select_charts(held):
    validate_counts(held, (120, 24, 24, 3))
    charts = np.flatnonzero(np.any(held[..., 0] > 0, axis=(1, 2)))
    if not len(charts):
        raise ValueError("Empty chart enrollment")
    if np.any(held[charts, ..., 0] == 0):
        raise ValueError("An enrolled chart has a missing signed setting")
    return charts.tolist()


def load_release(manifest=None):
    def read(path):
        return checked(path.name, path.read_bytes())

    schema = json.loads(read(HERE / "row_schema.json"))
    summary = json.loads(read(RUN / "signed-detector-summary.json"))
    center = json.loads(read(RUN / "level202-central.json"))
    read(HERE / "coupled_run.cpp")
    if (schema["schema"] != SCHEMA or schema["row_bytes"] != 48 or schema["maximum_cut"] != 2
            or RELEASE != "20261203-electric-seams-v1" or summary["release"] != RELEASE
            or center["release"] != RELEASE or summary["seed"] != center["base_seed"]
            or summary["rows_sha256"] != HASHES["rows.u8"]
            or center["inputs_sha256"]["rows.u8"] != HASHES["rows.u8"]
            or summary["bin_sha256"] != HASHES["signed-detector-counts.npz"]
            or summary["reporting_owners"] != center["reporting_owners"]):
        raise ValueError("Release, schema or preparation disagrees")
    if manifest is not None:
        public = json.loads(checked("manifest.json", manifest.read_bytes()))
        if (public["release"] != RELEASE or public["run"] != RUN.name or public["seed"] != summary["seed"]
                or public["files"][f"{RUN.name}/material/rows.u8"]["sha256"] != HASHES["rows.u8"]
                or public["files"][f"{RUN.name}/level202-central.json"]["sha256"] != HASHES["level202-central.json"]):
            raise ValueError("Public manifest describes a different run")
    with np.load(BytesIO(read(RUN / "signed-detector-counts.npz")), allow_pickle=False) as archive:
        if set(archive.files) != {"held", "formed_idle"}:
            raise ValueError("Unexpected count archive arrays")
        held, idle = archive["held"], archive["formed_idle"]
    validate_counts(held, (120, 24, 24, 3))
    validate_counts(idle, (3, 3, 3))
    old = chart_fit(held)
    if (int(held[..., 0].sum()) != summary["held_signed_trials"]
            or {axis: idle[i, i].tolist() for i, axis in enumerate("XYZ")} != summary["formed_idle_equal_axis"]):
        raise ValueError("Held or idle counts differ from the archive summary")
    compare(old, summary["most_sampled_chart"], tolerance=5e-12)
    table = checked("tables.bin", gzip.decompress((HERE / "tables.bin.gz").read_bytes()))
    entries = json.loads(read(HERE / "gauge/atomic-rechart.json"))["port_maps_and_native_word_witnesses"]
    return held, old, center, table, entries


def compare(actual, expected, tolerance=5e-10):
    if type(actual) is type(expected) is dict and actual.keys() == expected.keys():
        for key in actual:
            compare(actual[key], expected[key], tolerance)
    elif type(actual) is type(expected) is list and len(actual) == len(expected):
        for a, b in zip(actual, expected, strict=True):
            compare(a, b, tolerance)
    elif type(actual) is type(expected) is float and abs(actual - expected) <= tolerance:
        return
    elif type(actual) is not type(expected) or actual != expected:
        raise ValueError(f"Receipt differs: {actual!r} versus {expected!r}")


def sqrt_upper(value):
    return Fraction(isqrt((value * RATE_SCALE**2).__floor__()) + 1, RATE_SCALE)


def tail_log(dimension, alpha):
    with localcontext() as context:
        context.prec = 50
        ratio = Decimal(dimension * alpha.denominator) / Decimal(alpha.numerator)
        return Fraction(int(ratio.ln() * RATE_SCALE) + 1, RATE_SCALE)


def bernstein(dimension, alpha, variance, length):
    log = tail_log(dimension, alpha)
    return sqrt_upper(2 * variance * log) + 2 * length * log / 3


def positive_count(symmetric):
    """Exact inertia by Schur complements at thresholds with nonzero pivots."""
    work = [[Fraction(x) for x in row] for row in symmetric]
    result = 0
    for i, row in enumerate(work):
        pivot = row[i]
        if pivot == 0:
            raise ValueError("Zero pivot at the proposed spectral threshold")
        result += pivot > 0
        for j in range(i + 1, len(work)):
            for k in range(j, len(work)):
                work[j][k] -= row[j] * row[k] / pivot
    return result


def eigen_count(matrix, threshold):
    shifted = matrix - np.eye(len(matrix), dtype=object) * threshold
    return positive_count(shifted.tolist())


def singular_interval(integer_matrix, scale, index):
    """The SVD proposes endpoints, which exact Gram inertia verifies."""
    gram = integer_matrix @ integer_matrix.T
    proposal = np.linalg.svd(np.asarray(integer_matrix, dtype=float) / scale, compute_uv=False)[index]
    grid = 10**9
    for width in (2, 10, 100):
        lower = Fraction(max(0, int(proposal * grid) - width), grid)
        upper = Fraction(int(proposal * grid) + width, grid)
        try:
            if ((not lower or eigen_count(gram, (scale * lower)**2) > index)
                    and eigen_count(gram, (scale * upper)**2) <= index):
                return lower, upper
        except ValueError:
            continue
    raise ValueError("Could not verify the proposed singular-value interval")


def variance_upper(integer_matrix, scale):
    approximate = np.linalg.eigvalsh(np.asarray(integer_matrix, dtype=float) / scale)[-1]
    proposal = Fraction(ceil(approximate * RATE_SCALE) + 1, RATE_SCALE)
    try:
        if not eigen_count(integer_matrix, proposal * scale):
            return proposal
    except ValueError:
        pass
    return Fraction(max(sum(abs(x) for x in row) for row in integer_matrix.tolist()), scale)


def rates_and_counts(held, charts):
    panel = held[charts].astype(object).reshape(len(charts), 12, 2, 24, 3)
    counts = panel[..., 0]
    if np.any(counts == 0):
        raise ValueError("Signed contrasts require two positive denominators")
    means = panel[..., 1:] * RATE_SCALE // counts[..., None]
    # The difference of two floored rates has absolute error < 1 / RATE_SCALE.
    rates = (means[:, :, 0] - means[:, :, 1]).transpose(1, 0, 3, 2).reshape(12, -1)
    return rates, counts


def setting_variances(counts):
    return np.array([[[Fraction(1, 4*p) + Fraction(1, 4*m) for p, m in zip(*panel, strict=True)]
                      for panel in chart] for chart in counts], dtype=object)


def block_baseline(rates, counts):
    variances = setting_variances(counts)
    bounds = []
    for v, n in zip(variances, counts, strict=True):
        variance = max(max(v.sum(axis=0)), max(v.sum(axis=1)))
        bound = bernstein(36, BASELINE_ALPHA / (2 * len(counts)), variance, Fraction(1, n.min()))
        bounds.extend((bound, bound))
    epsilon = sqrt_upper(sum(b*b for b in bounds))
    numerical = sqrt_upper(Fraction(rates.size, RATE_SCALE**2))
    intervals = [singular_interval(rates, RATE_SCALE, i) for i in range(len(rates))]
    return epsilon, numerical, intervals, bounds


def frame_allowance(intervals, radius):
    lo = [max(0, a - radius) for a, _ in intervals]
    hi = [b + radius for _, b in intervals]
    trace_lower = sum(a*a for a in lo)
    square_trace_upper = sum(b**4 for b in hi)
    ratio = trace_lower**2 / square_trace_upper if trace_lower else 0
    eta = max(0, len(lo) * square_trace_upper / trace_lower**2 - 1) if trace_lower else None
    return {"trace_lower": float(trace_lower), "trace_square_upper": float(square_trace_upper),
            "effective_rank_lower": float(ratio), "rank_lower": ceil(ratio),
            "anisotropy_upper": float(eta) if eta is not None else None}


def load_bases(panel_order):
    archive = json.loads(checked(BASES.name, BASES.read_bytes()))
    if (archive["schema"] != "oph.reciprocal-seam.coupled.joint-detector-bases.v1"
            or archive["release"] != RELEASE or archive["calibration_sha256"] != TABLE_HASH
            or archive["denominator"] != DIRECTION_SCALE or archive["panel_order"] != panel_order):
        raise ValueError("Detector basis provenance or coordinates differ")
    return archive["designs"]


def directions(calibration, weights, basis):
    if basis["weights"] != weights.tolist():
        raise ValueError("Detector basis weights differ from the enrolled design")
    left = np.asarray(basis["input_numerators"], dtype=object)
    right = np.asarray(basis["output_numerators"], dtype=object)
    ports, blades = calibration.shape
    for matrix, shape in ((left, (ports, ports)), (right, (blades, ports))):
        if matrix.shape != shape or any(type(x) is not int or abs(x) > DIRECTION_SCALE for x in matrix.flat):
            raise ValueError("Malformed detector basis numerators")
    if np.any(right[np.repeat(weights == 0, 24)]):
        raise ValueError("Detector basis includes a zero-weight panel")
    # Singular values guide dimension selection and budget assumptions. The
    # rational directions come from the bound protocol, including in tied spaces.
    singular = np.linalg.svd(calibration * np.repeat(np.sqrt(weights), 24), compute_uv=False)
    return left, right, singular


def projection_variance_and_length(left, right, counts, arm):
    """Bounds for one marginal arm, summed across the enrolled charts."""
    k = left.shape[1]
    var_left = np.zeros((k, k), dtype=object)
    var_right = np.zeros_like(var_left)
    length = Fraction(0)
    for c, p, b in np.ndindex(counts.shape[0], 12, 24):
        u, v = left[p], right[48*c+24*arm+b]
        u_square, v_square = u @ u, v @ v
        if not (u_square and v_square):
            continue
        positive, negative = counts[c, p, :, b]
        if min(positive, negative) <= 0:
            raise ValueError("A projected contrast has a missing signed setting")
        variance = ceil((Fraction(1, 4*positive) + Fraction(1, 4*negative)) * RATE_SCALE)
        var_left += variance * v_square * np.outer(u, u)
        var_right += variance * u_square * np.outer(v, v)
        norm = sqrt_upper(Fraction(u_square * v_square, DIRECTION_SCALE**4))
        length = max(length, norm / min(positive, negative))
    scale = RATE_SCALE * DIRECTION_SCALE**4
    variance = max(variance_upper(v, scale) for v in (var_left, var_right))
    return variance, length


def projection_terms(u, v, counts, weights):
    active = [arm for arm in range(2) if any(weights[arm::2] > 0)]
    return [projection_variance_and_length(u, v, counts, arm) for arm in active]


def projected_radius(k, alpha, terms, multiplier=1):
    return sum(bernstein(2*k, alpha / len(terms), variance / multiplier, length / multiplier)
               for variance, length in terms)


def basis_condition_upper(u):
    gram_residual = u.T @ u - np.eye(u.shape[1], dtype=object) * DIRECTION_SCALE**2
    deviation = Fraction(max(sum(abs(x) for x in row) for row in gram_residual.tolist()), DIRECTION_SCALE**2)
    if deviation >= 1:
        raise ValueError("Rounded input basis lost independence")
    return sqrt_upper((1 + deviation) / (1 - deviation))


def resolved_rank(intervals, bound):
    return sum(lo > bound for lo, _ in intervals)


def projection(calibration, rates, counts, weights, alpha, basis):
    left, right, singular = directions(calibration, weights, basis)
    # Choose the largest predicted resolvable compression using only the table and denominators.
    excluded = []
    for k in range(12, 0, -1):
        u, v = left[:, :k], right[:, :k]
        terms = projection_terms(u, v, counts, weights)
        epsilon = projected_radius(k, alpha, terms)
        if singular[k-1] > epsilon:
            break
        excluded.append({"dimension": k, "calibrated_singular_value": float(singular[k-1]),
                         "statistical_error_upper": float(epsilon)})
    else:
        return {"dimension": 0, "rank_lower": 0, "larger_dimensions_excluded_by_design": excluded}
    scale = RATE_SCALE * DIRECTION_SCALE**2
    compressed = u.T @ rates @ v
    lo, hi = singular_interval(compressed, scale, k - 1)
    # Frobenius bounds also hold if the quantized SVD bases lose orthogonality.
    numerical = sqrt_upper(Fraction(rates.size * (u*u).sum() * (v*v).sum(), scale**2))
    gap = max(Fraction(0), lo - numerical - epsilon)
    condition = basis_condition_upper(u)
    return {"dimension": k, "rank_lower": k if gap else 0, "statistical_error_upper": float(epsilon),
            "arm_variance_and_summand_norm_upper": [[float(a), float(b)] for a, b in terms],
            "rate_quantization_error_upper": float(numerical), "sample_smallest_interval": [float(lo), float(hi)],
            "population_gain_lower": float(gap), "calibrated_singular_value_diagnostic": float(singular[k-1]),
            "input_basis_condition_upper": float(condition),
            "relative_calibration_error_upper_on_input_subspace":
                float(condition * (epsilon + numerical) / lo) if lo else None,
            "input_basis_integer_numerators": u.tolist(), "output_basis_integer_numerators": v.tolist(),
            "basis_denominator": DIRECTION_SCALE, "larger_dimensions_excluded_by_design": excluded}


def acquisition(calibration, counts, enrollment_weights, bases):
    # Fresh runs, one fixed full compression per proposal at 95%. Qualify the
    # attained per-setting quotas before applying the bound.
    proposals = {}
    designs = (
        ("unit_weights", np.ones(4), "unit_weights"),
        ("enrollment_weights", enrollment_weights, "enrollment_weighted"),
        ("chart_30_only", np.array([1., 1., 0., 0.]), "chart_30_only"),
    )
    for design, weights, basis_name in designs:
        u, v, singular = directions(calibration, weights, bases[basis_name])
        if basis_condition_upper(u) > Fraction(1001, 1000):
            raise ValueError("Acquisition accuracy requires a near-isometric input basis")
        # Gain floors are projected design assumptions in the quantized coordinates.
        # Round down the archival diagnostic, then explicitly allow drift from this floor.
        reference = Fraction(int(singular[-1] * 1000), 1000)
        if not reference:
            raise ValueError("Acquisition design requires a positive projected gain floor")
        # A blade with an exactly zero output coefficient in the quantized
        # compression needs no quota. This leaves its population rate unrestricted.
        active = (v.reshape(2, 2, 24, 12) != 0).any(axis=(1, 3))[:, None, None, :]
        rows = {}
        for allocation, quotas in (("balanced", np.broadcast_to(active, counts.shape).astype(object)),
                                   ("observed_mix", counts * active)):
            # Use n >= m*quotas. Bound once at m=1, then scale only the
            # variance and length terms, including their upward rounding.
            terms = projection_terms(u, v, quotas, weights)
            for drift in (Fraction(0), reference / 4, reference / 2):
                gain = reference - drift
                budget = {}
                for target, divisor in (("full_rank", 3), ("ten_percent_reconstruction", 12)):
                    margin = gain / divisor - Fraction(1, 10**9)
                    # Invert the monotone bound using rational comparisons.
                    low, high = 0, 1
                    while projected_radius(12, Fraction(1, 20), terms, high) > margin:
                        low, high = high, high * 2
                    while high - low > 1:
                        mid = (low + high) // 2
                        if projected_radius(12, Fraction(1, 20), terms, mid) <= margin:
                            high = mid
                        else:
                            low = mid
                    multiplier = high
                    budget[target] = {"quota_multiplier": multiplier,
                                      "total_signed_bookings": int(multiplier * quotas.sum())}
                rows.setdefault(allocation, []).append({"projected_gain_floor": float(gain), **budget})
        proposals[design] = {"weights": weights.tolist(), "archival_gain_floor_assumption": float(reference),
                             "active_blades_by_chart": [np.flatnonzero(row).tolist() for row in active[:, 0, 0]],
                             "allocations": rows}
    return proposals


def report(manifest=None):
    held, legacy, center, table, entries = load_release(manifest)
    charts = select_charts(held)
    if charts != [30, 31]:
        raise ValueError("Enrolled menu differs from the structural certificate")
    panel_order = [[c, a] for c in charts for a in ("raw", "corrected")]
    bases = load_bases(panel_order)
    structure, model, _ = exact_structure(charts, entries, table)
    calibrated = table_probabilities(table)[charts, 1:25].copy()
    # Production sets these probabilities to 1/2 by the flux-sector argument.
    calibrated[:, :, 22:] = .5
    calibrated = (calibrated[:, ::2] - calibrated[:, 1::2]).transpose(1, 0, 3, 2).reshape(12, -1)
    rates, counts = rates_and_counts(held, charts)
    enrollment = np.asarray(counts.sum(axis=(1, 2, 3)), dtype=float)
    weights = np.repeat(enrollment / enrollment.sum(), 2)
    epsilon, numerical, intervals, blocks = block_baseline(rates, counts)
    direct_rank = resolved_rank(intervals, epsilon + numerical)
    comparator_weights = np.zeros_like(weights)
    comparator_weights[2 * int(enrollment.argmax()) + 1] = 1
    # Cover the weight specifications examined during development. The
    # symmetric part of each compression is covered on the same error event.
    designs = {
        "enrollment_weighted": weights,
        "unit_weights": np.ones_like(weights),
        "rounded_enrollment_weighted": np.round(weights, 2),
        "corrected_single_chart": comparator_weights,
    }
    candidate_projections = {name: {"weights": design.tolist(),
                                   **projection(calibrated, rates, counts, design, PROJECTION_ALPHA, bases[name])}
                             for name, design in designs.items()}
    for name in ("unit_weights", "rounded_enrollment_weighted"):
        for key in ("input_basis_integer_numerators", "output_basis_integer_numerators"):
            candidate_projections[name].pop(key, None)
    singular = np.linalg.svd(model, compute_uv=False)
    response_energy = singular**2
    data = {"schema": "oph.reciprocal-seam.coupled.joint-detector.v1", "row_schema": SCHEMA,
            "release": RELEASE, "source_revisions": {
                "OPH_upstream_main": SOURCE, "OPH_origin_main": SOURCE,
                "RH_upstream_main": RH, "RH_origin_main": RH},
            "input_sha256": HASHES, "observer_0_native_address": center["observer_native_address"],
            "seed": center["base_seed"], "selection": "All positive-enrollment charts, requiring every signed setting",
            "charts": charts, "trial_counts": [int(n) for n in enrollment],
            "minimum_signed_setting_counts": [int(n.min()) for n in counts],
            "panel_order": panel_order,
            "coverage": "95% conditional on booked settings and independent owner outcomes within each marginal arm in the Born-draw model",
            "alpha": {"block_and_frame": float(BASELINE_ALPHA),
                      "each_of_four_projection_designs": float(PROJECTION_ALPHA)},
            "legacy_single_chart": legacy, "structure": structure,
            "calibrated_singular_values_diagnostic": singular.tolist(),
            "unweighted": {"statistical_error_upper": float(epsilon), "block_errors_upper": list(map(float, blocks)),
                           "rate_quantization_error_upper": float(numerical),
                           "sample_singular_intervals": [[float(lo), float(hi)] for lo, hi in intervals],
                           "rank_lower": direct_rank, "frame": frame_allowance(intervals, epsilon + numerical),
                           "calibrated_effective_rank_diagnostic": float(response_energy.sum()**2 / (response_energy**2).sum())},
            "candidate_projections": candidate_projections,
            "joint_population_rank_lower_95": max(direct_rank, *(p["rank_lower"] for p in candidate_projections.values())),
            "acquisition_projections": acquisition(calibrated, counts, weights, bases)}
    return data


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--baseline", action="store_true", help="reproduce the deposited count summary")
    mode.add_argument("--verify", action="store_true", help="check the joint result against the deposited receipt")
    parser.add_argument("--manifest", type=Path, help="optionally check the public run manifest")
    args = parser.parse_args()
    if args.baseline:
        print(json.dumps(load_release(args.manifest)[1], indent=2))
    else:
        result = json.loads(json.dumps(report(args.manifest)))
        if args.verify:
            compare(result, json.loads(RESULT.read_bytes()))
            print(f"Verified the joint detector receipt, with rank lower bound {result['joint_population_rank_lower_95']}.")
        else:
            print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
