"""Reduce joined observer records to the driven guide's finite wave equation."""

import argparse
from hashlib import sha256
from itertools import product
import json
from math import atan2, cos, pi, sin
from pathlib import Path

import numpy as np

from .. import schedule
from . import verify


HERE = Path(__file__).resolve().parent
DWELL = schedule.DELTA
RATIO = 2 / 65
X = np.array([[0, 1], [1, 0]], dtype=complex)
Y = np.array([[0, -1j], [1j, 0]], dtype=complex)
Z = np.diag([1.0, -1.0]).astype(complex)
IDENTITY = np.eye(2, dtype=complex)
SIGNS = tuple(product((1, -1), repeat=2))


def register_operator(n, site, basis):
    op = np.array([[1.0]], dtype=complex)
    for i in range(n):
        op = np.kron(op, X if i < site else basis if i == site else IDENTITY)
    return op


def ordering_layer(degrees, dwell):
    piece, t, _ = verify.guard_piece(degrees, dwell / 2)
    swap = verify.native_layer(degrees, 0, pi)
    return swap @ piece @ swap @ piece, dwell + 4 * t + 2 * pi


def two_sign_law(unitary, first, last):
    """Joint sequential projective reads on the equally weighted sharp stock."""
    identity = np.eye(len(unitary))
    return [
        float(
            np.linalg.norm(
                ((identity + t * last) / 2) @ unitary @ ((identity + s * first) / 2),
                "fro",
            )**2 / len(unitary)
        )
        for s, t in SIGNS
    ]


def signed_product(probabilities):
    return sum(s * t * p for (s, t), p in zip(SIGNS, probabilities, strict=True))


def calibrate(degrees, dwell):
    flag, _ = verify.inventory(degrees[:2])
    pulse = verify.native_layer(degrees[:2], 0, DWELL)[np.ix_(flag, flag)]
    a_tapes = [two_sign_law(pulse, Z, Z), two_sign_law(pulse, Y, Z)]
    phi_a = atan2(-signed_product(a_tapes[1]), signed_product(a_tapes[0]))

    b_layer, elapsed = ordering_layer(degrees[:4], dwell)
    flag, _ = verify.inventory(degrees[:4])
    link = b_layer[np.ix_(flag, flag)]
    receiver, adjacent = np.kron(Y, IDENTITY), np.kron(X, Z)
    b_tapes = [two_sign_law(link, receiver, receiver), two_sign_law(link, adjacent, receiver)]
    phi_b = atan2(signed_product(b_tapes[1]), signed_product(b_tapes[0]))
    return (phi_a, phi_b), DWELL + elapsed, {"intra": a_tapes, "link": b_tapes}


def heisenberg(n, a, b):
    operator = np.eye(2 * n)
    schedule.rotate_pairs(operator, np.arange(0, 2 * n, 2), -a)
    schedule.rotate_pairs(operator, np.arange(1, 2 * n - 1, 2), b)
    return operator


def check_reduction(degrees, dwell, a, b):
    # An independent full rail-word action checks the scheduled native
    # period rather than injecting the compressed update into the readout.
    for n in (2, 3, 4):
        rails = degrees[:2*n]
        flags, _ = verify.inventory(rails)
        layer, _ = ordering_layer(rails, dwell)
        native = layer @ verify.native_layer(rails, 0, DWELL)
        u = native[np.ix_(flags, flags)]
        strings = [register_operator(n, j, basis) for j in range(n) for basis in (Z, Y)]
        r = heisenberg(n, a, b)
        for row, operator in zip(r, strings, strict=True):
            predicted = np.einsum("i,ijk->jk", row, strings)
            np.testing.assert_allclose(u.conj().T @ operator @ u, predicted, atol=1e-12, rtol=0)
    n = 4
    for steps in (1, 2, 3):
        native_held = np.linalg.matrix_power(u, steps)
        coefficients = np.linalg.matrix_power(r, steps)
        for i in range(n):
            for j in (0, n // 2, n - 1):
                observed = two_sign_law(native_held, strings[2*j], strings[2*i])
                expected = [(1 + s * t * coefficients[2*i, 2*j]) / 4 for s, t in SIGNS]
                np.testing.assert_allclose(observed, expected, atol=1e-12, rtol=0)


def tape(n, a, b):
    r = heisenberg(n, a, b)
    origin = n // 2
    offsets = np.arange(-6, 7)
    sites = 2 * (origin + offsets)
    signed = []
    for steps in range(6):
        co = np.linalg.matrix_power(r, steps)[sites, 2*origin]
        signed.append(co * (-1.0)**offsets)
    signed = np.asarray(signed)
    return np.array([(1 + s * t * signed) / 4 for s, t in SIGNS]).transpose(1, 2, 0)


def recurrence_error(probabilities, a, b):
    np.testing.assert_allclose(probabilities.sum(axis=-1), 1, atol=1e-12, rtol=0)
    assert probabilities.min() >= 0
    z = probabilities @ np.array([s*t for s, t in SIGNS])
    anchor = z[1:-1, 1:-1]
    adjacent = z[1:-1, :-2] + z[1:-1, 2:]
    residual = z[2:, 1:-1] + z[:-2, 1:-1] - 2*cos(a)*cos(b)*anchor - sin(a)*sin(b)*adjacent
    return float(np.max(abs(residual))), float(np.max(abs(z[:, :6])))


def run():
    _, degrees = verify.certify_route()
    conditions = {}
    for duty in (1, 0.5):
        dwell = duty * RATIO * DWELL
        angles, elapsed, calibrations = calibrate(degrees, dwell)
        a, b = angles
        check_reduction(degrees, dwell, a, b)
        if duty == 1:
            common = angles
        panels = []
        for n in (23, 45):
            bank = tape(n, a, b)
            error, motion = recurrence_error(bank, a, b)
            native_error = recurrence_error(bank, *common)[0]
            assert error < 1e-10 and motion > 1e-3
            if duty != 1:
                assert native_error > 1e-3
            panels.append({
                "dimers": n, "sender": n // 2,
                "all_two_sign_probabilities": bank.tolist(),
                "own_recurrence_error": error, "native_recurrence_error": native_error,
                "nonzero_displacement_contrast": motion,
            })
        conditions[str(duty)] = {
            "isolated_two_sign_calibrations": calibrations,
            "independent_angles": angles,
            "logical_period_in_exchange_clock": elapsed,
            "phase_step_rest_mass": abs(a - b) / elapsed,
            "continuum_squared_speed": ((abs(a - b) / sin(abs(a - b))) if a != b else 1)
            * sin(a) * sin(b) / elapsed**2,
            "panels": panels,
        }
    return {
        "protocol_sha256": sha256((HERE / "WAVE_PROTOCOL.md").read_bytes()).hexdigest(),
        "outcome_signs": SIGNS,
        "receiver_offsets": list(range(-6, 7)),
        "period_appointments": list(range(6)),
        "conditions": conditions,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true", help="Create the exploratory record")
    args = parser.parse_args()
    path = HERE / "wave_receipt.json"
    result = run()
    if args.write:
        with path.open("x") as f:
            f.write(json.dumps(result, indent=2, allow_nan=False) + "\n")
    else:
        verify.compare(json.loads(path.read_bytes()), result)
    print("Two-sign records reproduce the native impulse recurrence and the moving control.")


if __name__ == "__main__":
    main()
