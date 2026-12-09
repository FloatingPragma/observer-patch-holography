"""Compare two regional readings of one tagged seam tangent using its published receipt.

The original experiment records unconditional seam counts. Conditional selector
readings below are predictions for additional instruments in the stated controls.
"""

import argparse
from hashlib import sha256
import json
from math import atanh, floor, log, pi, sqrt
from pathlib import Path

from sympy import Matrix, Rational, diff, eye, simplify, symbols, zeros

from .. import rim_optics as rim

HERE = Path(__file__).resolve().parent
RECEIPT_HASH = "1f2079cb33029b5b7459cb6b0a228745a1573ccaa4682b183bc188d48fed5d6a"
HALF = Rational(1, 2)
X = Matrix([[0, 1], [1, 0]])
Z = Matrix.diag(1, -1)


def check():
    raw = (HERE / "rim-reference.json").read_bytes().replace(b"\r\n", b"\n")
    assert sha256(raw).hexdigest() == RECEIPT_HASH
    receipt = json.loads(raw)
    assert (receipt["release"], receipt["run"]) == (rim.RELEASE, rim.RUN)
    manifest = rim.ARCHIVE / rim.RELEASE / "observations" / rim.RUN / "manifest.json"
    assert receipt["manifest_sha256"] == rim.MANIFEST
    if manifest.is_file():
        assert sha256(manifest.read_bytes()).hexdigest() == rim.MANIFEST
    booking = receipt["bookings"]["source"]
    assert booking["rows"] == [52, 40] and booking["opening_and_swapped_flux"] == [3, 0]
    assert booking["bare_booked_exchange_gain"] == 1

    # B is the lower-field opening. In the supported two-word sector a half-turn
    # is the energy-axis reflection up to phase, with flip amplitude -J/2.
    original = (eye(2) - Z) / 2
    first_flux, second_flux = booking["opening_and_swapped_flux"]
    imbalance = Rational(first_flux**2 - second_flux**2, 18)
    axis = imbalance * Z - booking["bare_booked_exchange_gain"] * X
    gap_sq = imbalance**2 + booking["bare_booked_exchange_gain"] ** 2
    half_turn = axis * original * axis / gap_sq
    assert half_turn**2 == half_turn and half_turn.trace() == 1

    # In this comparison rotate only the no-turn branch around Y through
    # -2 arctan(2t). This two-sided path is a proposed conditional operation.
    # The ket (2t,1)/sqrt(1+4t²) gives a rational projector with no phase choice.
    t = symbols("t", real=True)
    ket = Matrix([2 * t, 1])
    rotated = ket * ket.T / (1 + 4 * t**2)
    marginal = (rotated + half_turn) / 2
    assert rotated.subs(t, 0) == original and simplify(rotated**2 - rotated) == zeros(2)
    assert marginal.diff(t).subs(t, 0) == X
    assert marginal.subs(t, 0) == (eye(2) + 2 * X / 5 - Z / 5) / 2
    assert (axis * X).trace() / 2 == -1

    # Both regional descriptions have the same seam marginal for EVERY t. In
    # one a fair bit is independent. In the other the two pure branches are
    # distinguished by the selector bit, hence its joint entropy is log(2).
    independent = Matrix.diag(marginal, marginal) / 2
    flagged = Matrix.diag(rotated, half_turn) / 2
    assert independent[:2, :2] + independent[2:, 2:] == marginal
    assert flagged[:2, :2] + flagged[2:, 2:] == marginal
    assert (
        simplify(2 * flagged**2 - flagged) == zeros(4)
        and flagged.trace().simplify() == 1
    )

    # For a fair noisy flag with probability q of the correct bit, the two
    # conditional 2x2 matrices have equal spectra. Their eigenvalue difference
    # is L = sqrt(1-4 det rho). The derivative of their entropy is -atanh(L) L'.
    projector_plus = (eye(2) + X) / 2
    slopes, pairs = {}, {}
    for q in (HALF, Rational(3, 4), 1):
        first = q * rotated + (1 - q) * half_turn
        second = (1 - q) * rotated + q * half_turn
        assert simplify((first + second) / 2 - marginal) == zeros(2)
        assert simplify(first.det() - second.det()) == 0
        pairs[q] = [
            (projector_plus * state.subs(t, 0)).trace() for state in (first, second)
        ]
        if q == 1:
            slopes[q] = 0.0
        else:
            length_sq = simplify(1 - 4 * first.det())
            exact = (length_sq.subs(t, 0), diff(length_sq, t).subs(t, 0))
            assert exact == (
                (Rational(1, 5), Rational(8, 5))
                if q == HALF
                else (Rational(2, 5), Rational(6, 5))
            )
            length = sqrt(float(exact[0]))
            assert 0 < length < 1  # both joint blocks are full rank
            slopes[q] = -atanh(length) * float(exact[1]) / (2 * length)
    assert pairs == {
        HALF: [Rational(7, 10)] * 2,
        Rational(3, 4): [Rational(3, 5), Rational(4, 5)],
        1: [HALF, Rational(9, 10)],
    }
    assert slopes[HALF] < slopes[Rational(3, 4)] < slopes[1]

    beta = log((sqrt(5) + 1) / (sqrt(5) - 1)) / sqrt(float(gap_sq))
    reference = next(r for r in booking["references"] if r["initial"] == "swapped")
    parity = next(
        s for s in reference["phase_resolved_tests"] if s["panel"] == "even_minus_odd"
    )
    lo, hi = parity["measured_modular_slope_99"]
    assert abs(slopes[HALF] + beta) < 1e-12 and lo < -beta < hi < 0
    assert abs(beta - reference["beta_per_contact_unit"]) < 1e-12

    # At acquired gap g and dwell T the half-turn branch gives
    # p(+X) = 1/2 + (1-cos(g*T))/5 by rotating B about the measured energy axis.
    # Its distance below 9/10 is at most |g*T-pi|²/10 throughout the gap band.
    phase_error = max(
        abs(g * booking["measured_half_turn"] - pi) for g in booking["gap_interval_99"]
    )
    min_pulse = 0.9 - phase_error**2 / 10
    assert min_pulse > 0.8999
    print(
        f"Seam and independent-bit entropy slope {slopes[HALF]:.9f} nats per unit tangent."
    )
    print(
        f"Joint slopes with 75% and perfect selector fidelity: {slopes[Rational(3, 4)]:.9f} and 0."
    )
    print(
        f"Predicted +X conditional on the perfect bit: 1/2 and at least {floor(min_pulse * 1e8) / 1e8:.8f} "
        "at the calibrated dwell (before sampling)."
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--verify",
        action="store_true",
        help="run the read-only receipt check (default)",
    )
    parser.parse_args()
    if not __debug__:
        raise RuntimeError(
            "Run without optimization so that every scientific check executes."
        )
    check()
