"""Which later blue-stock readings follow from the complete initial energy law?"""

import argparse
from fractions import Fraction
import json
from math import comb, factorial
from pathlib import Path

import numpy as np
import sympy as sp

from . import probe


HERE = Path(__file__).resolve().parent
HOMES = (3, 4, 5, 6, 7)
BLUE_HOME = 0
DWELL = 4
SCALE = 10**12


def picounits(value):
    return round(Fraction(value) * SCALE)


def source_columns():
    return [probe.INDEX[(g, BLUE_HOME)] for g in HOMES]


def compressed_moments(twice):
    """Exact restrictions of I,K,...,K^8 to the five source words, K=2H."""
    ids = source_columns()
    K = sp.Matrix(twice.tolist())
    columns = sp.eye(len(twice))[:, ids]
    moments = []
    for _ in range(9):
        moments.append(columns[ids, :])
        columns = K * columns
    return moments


def reflection_coordinates(matrix):
    n = len(HOMES)
    if matrix != matrix.T or matrix != matrix[::-1, ::-1]:
        raise ValueError("The record is outside the real reflection-even space")
    return [matrix[i, j] for i in range(n) for j in range(i, n)
            if (i, j) <= (n - 1 - j, n - 1 - i)]


def receiver_effects(twice):
    """Reduced blue-site effects from integer series; discard the common phase."""
    columns = np.eye(len(twice), dtype=int)[:, source_columns()]
    powers = probe.centered_powers(twice, columns)
    real, imag, den = probe.amplitude_numerators(powers, DWELL)
    result = []
    for b in range(probe.N):
        r, s = real[probe.B == b], imag[probe.B == b]
        # Round for deposition only after forming the restricted effect.
        re = sp.Matrix((r.T @ r + s.T @ s).tolist()) / den**2
        im = sp.Matrix((r.T @ s - s.T @ r).tolist()) / den**2
        result.append((re, im))
    # Integral remainder for a unitary exponential of a self-adjoint matrix;
    # ||H-2I||<=2. Bound all site effects and both five-step distance scores.
    eps = Fraction((2*DWELL)**(probe.DEGREE+1), factorial(probe.DEGREE+1))
    assert 5 * eps * (2+eps) < Fraction(1, 10**65)
    return result


def score(effects, weights):
    return tuple(sum((w * pair[i] for w, pair in zip(weights, effects, strict=True)),
                     sp.zeros(len(HOMES))) for i in (0, 1))


def energy_predictor(moments, effects):
    """Polynomial in total energy that predicts one reflection-even range score."""
    A = sp.Matrix([reflection_coordinates(m) for m in moments]).T
    determinant = int(A.det())
    assert abs(determinant) == 4200
    near, _ = score(effects, [min(b, probe.N-b) for b in range(probe.N)])
    # Work at fixed integer precision. The resulting operator error is bounded
    # by its largest absolute row sum for every normalized real preparation.
    rounded = near.applyfunc(lambda v: sp.Rational(picounits(v), SCALE))
    target = sp.Matrix(reflection_coordinates(rounded))
    coeff = list(A.inv() * target)
    matched = sum((c*m for c, m in zip(coeff, moments, strict=True)), sp.zeros(len(HOMES)))
    assert matched == rounded
    # A finite binomial-polynomial bound on [0,8] for f(K). Bernstein
    # coefficients enclose the range on each interval by convexity.
    low, high = [], []
    for i in range(64):
        x, width = sp.Rational(i, 8), sp.Rational(1, 8)
        powers = [sum(coeff[k]*comb(k, j)*x**(k-j)*width**j for k in range(j, 9)) for j in range(9)]
        bernstein = [sum(powers[k]*sp.Rational(comb(j, k), comb(8, k))
                         for k in range(j+1)) for j in range(9)]
        low.append(min(bernstein))
        high.append(max(bernstein))
    # The norm of the compressed rounding error is <= 5/(2*SCALE).
    return dict(moment_degrees=list(range(9)), coordinate_determinant=determinant,
                polynomial_in_twice_energy=list(map(str, coeff)), prediction_error_picosteps=3,
                polynomial_min_floor=int(sp.floor(min(low))), polynomial_max_ceil=int(sp.ceiling(max(high))))


def witnesses(moments, effects):
    # Column vectors are ordered by initial green owner; blue starts at 0.
    left = sp.Matrix([1, 0, 1, 0, -1])
    right = left[::-1, :]
    reflected = []
    conjugate = []
    for re, im in effects:
        reflected.append(picounits(((left.T*re*left)[0] - (right.T*re*right)[0])/3))
        # rho_35=-i/2 for (|3>+i|5>)/sqrt(2).
        conjugate.append(picounits(-2 * im[0, 2]))
    assert reflected[2] == -reflected[8] and reflected[2] > 44*10**9
    assert all(reflected[b] == -reflected[-b % probe.N] for b in range(probe.N))
    range_re, range_im = score(effects, [min((b-4) % probe.N, (4-b) % probe.N) for b in range(probe.N)])
    mean = (range_re[0, 0] + range_re[2, 2])/2
    half_width = abs(range_im[0, 2])
    assert moments[1][0, 0] == moments[1][2, 2] == 4 and moments[1][0, 2] == 0
    assert moments[2][0, 0] == moments[2][2, 2] == 20 and moments[2][0, 2] == 1
    # K^2 fixes the real coherence and K^5 then separates the home weights.
    # Hence even the *full* energy histogram leaves precisely the phase interval.
    assert (moments[5][0, 0], moments[5][2, 2], moments[5][0, 2]) == (4298, 4304, 960)
    # Held partly coherent example: p=1/3, real and imaginary coherence
    # 1/6 and -1/4. Independently prepared copies supply the three local
    # scores on green home, odd swap, and home after a quarter-turn.
    p, odd, bright = sp.Rational(1, 3), sp.Rational(1, 3), sp.Rational(1, 4)
    x, y = sp.Rational(1, 2)-odd, bright-sp.Rational(1, 2)
    assert x*x+y*y <= p*(1-p)
    prediction = p*range_re[0, 0]+(1-p)*range_re[2, 2]+2*(x*range_re[0, 2]+y*range_im[0, 2])
    sensitivity = abs(range_re[0, 0]-range_re[2, 2])+2*(abs(range_re[0, 2])+abs(range_im[0, 2]))
    return dict(reflection_left_minus_right_blue_prob_trillionths=reflected,
                conjugate_plus_minus_blue_prob_trillionths=conjugate,
                matched_two_site_energy_mean="2", matched_two_site_second_moment="5",
                range_to_home_4_plus_i_picosteps=picounits(mean-range_im[0, 2]),
                range_to_home_4_minus_i_picosteps=picounits(mean+range_im[0, 2]),
                sharp_width_picosteps=picounits(2*half_width),
                source_pointer_probabilities=list(map(str, (p, odd, bright))),
                predicted_mixed_range_picosteps=picounits(prediction),
                local_probability_error_gain_ceiling_thousandths=int(sp.ceiling(1000*sensitivity)))


def result():
    twice = probe.twice_generator(probe.native_bonds())
    moments = compressed_moments(twice)
    effects = receiver_effects(twice)
    return dict(**probe.input_record(),
                blue_launch=BLUE_HOME, green_source=HOMES, exposure=DWELL,
                complete_energy=energy_predictor(moments, effects),
                preparations=witnesses(moments, effects))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--verify", action="store_true")
    mode.add_argument("--write", action="store_true")
    args = parser.parse_args()
    raw = json.dumps(result(), indent=2) + "\n"
    path = HERE / "energy_record.json"
    if args.write:
        path.write_text(raw, encoding="utf-8", newline="\n")
    elif json.loads(raw) != json.loads(path.read_bytes()):
        raise SystemExit("Full-energy certificate or held material range differs")
