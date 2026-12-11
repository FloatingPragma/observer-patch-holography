"""Ten energy bins predict the dwell-four blue range on the real five-home family."""

import argparse
from fractions import Fraction
import json
from math import ceil, factorial, isqrt

import numpy as np

from . import energy_record as energy
from . import probe


EDGES = tuple(Fraction(40*j + 1, 100) for j in range(1, 10))
FRAME_SCALE = 10**14
WEIGHT_SCALE = 10**10
RANGE_ERROR = Fraction(1, 10**9)
SEPARATION = Fraction(8, 1000)
MONTE_CARLO_ERROR = Fraction(1, 100)


def target_grid(twice):
    effects = energy.receiver_effects(twice)
    real, _ = energy.score(effects, [min(b, probe.N-b) for b in range(probe.N)])
    return np.array(real.applyfunc(energy.picounits).tolist(), dtype=np.int64)


def nearest_ints(values, denominator):
    return np.rint(values * denominator).astype(np.int64)


def bin_weights(values, modes, target):
    """Minimum Euclidean norm fit to the full 5x5 real compression."""
    bins = np.searchsorted(np.array(EDGES, dtype=float), values, side="right")
    rows = modes[energy.source_columns()]
    restricted = [rows[:, bins == b] for b in range(len(EDGES)+1)]
    design = np.array([(u @ u.T).ravel() for u in restricted]).T
    weights, _, rank, _ = np.linalg.lstsq(design, target.ravel()/energy.SCALE, rcond=1e-11)
    assert rank == 9
    return nearest_ints(weights, WEIGHT_SCALE)


def frobenius_upper(numerators, denominator):
    """Rational upper bound by rounding the integer square root outwards."""
    norm_squared = sum(value*value for value in numerators.flat)
    lower = isqrt(norm_squared)
    return Fraction(lower + (lower*lower < norm_squared), denominator)


def certify(twice, values, modes, weights, target):
    """Certify the *true* spectral-bin effect from any rounded candidate frame.

    For Q on the decimal grid and diagonal D, put R=HQ-QD. A column's norm
    outside the bin of its D entry is <= its residual norm / the distance d to
    the nearest internal edge. For S=w(H) the Frobenius norm of SQ-Qw(D) is
    then <= span(w) ||R||_F/d. Use S(I-QQ*)+(SQ-Qw(D))Q* and ||Q||<=1+eta.
    The calculation rounds each Frobenius bound outward with integer arithmetic.
    """
    s = FRAME_SCALE
    Q = nearest_ints(modes, s).astype(object)
    D = nearest_ints(values, s).astype(object)
    cuts = [int(edge*s) for edge in EDGES]
    bins = np.searchsorted(cuts, D, side="right")
    gap = Fraction(min(abs(v-c) for v in D for c in cuts), s)
    assert gap > 0
    gram = Q @ Q.T - np.eye(len(Q), dtype=int).astype(object)*s**2
    eta = frobenius_upper(gram, s**2)
    assert eta < 1
    residual = s*(twice.astype(object) @ Q) - 2*Q*D
    r = frobenius_upper(residual, 2*s**2)
    # For a true left eigenvector u, ||u*Q|| >= sqrt(1-eta).
    # At least one D entry lies within r/sqrt(1-eta) of its eigenvalue.
    spectral_separation = gap - r/(1-eta)
    scores = weights.astype(object)
    span = Fraction(max(scores)-min(scores), WEIGHT_SCALE)
    norm = Fraction(max(abs(scores)), WEIGHT_SCALE)
    spectral_error = norm*eta + span*(1+eta)*r/gap
    rows = Q[energy.source_columns()]
    denom = s**2 * WEIGHT_SCALE
    compressed = (rows*scores[bins]) @ rows.T
    diff = energy.SCALE*compressed - denom*target.astype(object)
    row_error = Fraction(max(sum(abs(row)) for row in diff), energy.SCALE*denom)
    # Near-home score is bounded by five. receiver_effects proves its Taylor
    # remainder below 10^-65; picounit rounding contributes five half-picounits.
    target_error = Fraction(5, 2*energy.SCALE) + Fraction(1, 10**65)
    return spectral_error + row_error + target_error, spectral_separation


def sample_bound(span):
    # log(2/0.01) < 5.3, certified by the positive exponential series.
    log_upper = Fraction(53, 10)
    assert sum(log_upper**j/factorial(j) for j in range(21)) > 200
    return ceil(span**2 * log_upper / (2*MONTE_CARLO_ERROR**2))


def result():
    binding = probe.input_record()
    twice = probe.twice_generator(probe.native_bonds())
    target = target_grid(twice)
    values, modes = np.linalg.eigh(twice/2)
    weights = bin_weights(values, modes, target)
    certified, gap = certify(twice, values, modes, weights, target)
    if certified >= RANGE_ERROR or gap <= SEPARATION:
        raise ValueError("Spectral-bin range accuracy or bin-edge separation failed")
    span = Fraction(int(max(weights)-min(weights)), WEIGHT_SCALE)
    complete = json.loads((probe.HERE / "energy_record.json").read_bytes())["complete_energy"]
    old_span = complete["polynomial_max_ceil"] - complete["polynomial_min_floor"]
    return {
        "manifest_sha256": binding["manifest_sha256"],
        "ordered_observers": binding["ordered_observers"],
        "blue_launch_and_range_origin": energy.BLUE_HOME, "real_green_homes": list(energy.HOMES),
        "exchange_dwell": energy.DWELL, "internal_energy_bin_edges": [str(v) for v in EDGES],
        "weights_denominator": WEIGHT_SCALE, "range_weight_numerators": weights.tolist(),
        "score_span": str(span), "operator_error_strictly_below_ring_hops": str(RANGE_ERROR),
        "true_spectral_distance_from_internal_edges_above": str(SEPARATION),
        "independent_preparations_for_99_percent_sampling_half_width_0.01": {
            "ten_bin_bound": sample_bound(span), "polynomial_span_bound": old_span,
            "polynomial_preparations_bound": sample_bound(Fraction(old_span)),
        },
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--verify", action="store_true")
    mode.add_argument("--write", action="store_true")
    args = parser.parse_args()
    path = probe.HERE / "binned.json"
    output = result()
    if args.write:
        path.write_text(json.dumps(output, indent=2) + "\n", encoding="utf-8", newline="\n")
    elif output != json.loads(path.read_bytes()):
        raise SystemExit("Ten-bin detector certificate differs from binned.json")
    else:
        print("Verified the ten-bin range weights, spectral gap and finite-sample bound.")
