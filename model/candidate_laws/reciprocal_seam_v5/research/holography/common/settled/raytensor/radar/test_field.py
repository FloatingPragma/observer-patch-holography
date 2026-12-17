"""A dimensionless Ricci check on the 24-direction design.

All tidal tensors here are algebraic controls. The only existing source data
used are the calibrated sign estimates and documented opening manifest.
"""

import json
from hashlib import sha256
from math import pi
from pathlib import Path

import sympy as s

from . import isotropy as i

HERE = Path(__file__).resolve().parent
D = s.Rational(7, 128)
DRIVE = D**2 / 36
Z = s.Rational("0.424413181578")
P = s.Matrix([1, s.Rational(3, 5), s.Rational(4, 5), 0])
G = i.ETA


def contraction():
    """Rows in row-major order give Ric_ab = sum g^mm R_mamb."""
    out = s.zeros(16, 21)
    for j in range(4):
        for k in range(4):
            for m in range(4):
                if m in (j, k):
                    continue
                pair = [i.PLANES.index(tuple(sorted((m, a)))) for a in (j, k)]
                sign = 1 if (m < j) == (m < k) else -1
                out[4 * j + k, i.KEYS.index(tuple(sorted(pair)))] += sign * G[m, m]
    return out


C = contraction()


def infer(data):
    """Recover dimensionless Ricci excess from measured directional limits only."""
    riemann, rates = i.decode(data)
    ric = (C * riemann).reshape(4, 4)
    scalar = (G * ric).trace()
    if scalar <= 0:
        raise ValueError("Positive scalar calibration unavailable")
    return 12 * ric / scalar - 3 * G, scalar, rates


def embed(response):
    """Build a curvature from prescribed trace-free Ricci in radius units."""
    assert (G * response).trace() == 0
    extra = []
    for a, b in i.KEYS:
        m, j = i.PLANES[a]
        n, k = i.PLANES[b]
        extra.append(
            (
                G[m, n] * response[j, k]
                - G[m, k] * response[j, n]
                + G[j, k] * response[m, n]
                - G[j, n] * response[m, k]
            )
            / 2
        )
    return i.ROUND + s.Matrix(extra)


def readings(tensor, rates):
    assert (i.BIANCHI * tensor)[0] == 0
    return {
        (j, name): rates[j] * (i.rows()[j, name] * tensor)[0]
        for j, labels in i.DESIGN.items()
        for name in labels
    }


def weyl():
    # Two opposite mixed entries cancel under contraction.
    w = s.zeros(21, 1)
    for pair, charge in [((1, 3), 1), ((2, 4), -1)]:
        w[i.KEYS.index(pair)] = s.Rational(charge, 47)
    assert C * w == s.zeros(16, 1)
    return w


def test_signed_readings_and_direction():
    assert abs(float(Z) - 4 / (3 * pi)) < 1e-12
    assert (P.T * G * P)[0] == 0
    rates = dict(zip(i.DESIGN, [3, s.Rational(3, 11), 7, 29, 2], strict=True))
    for sign in (1, -1):
        # A different unknown common rate in each bank is allowed.
        local = {k: v if sign == 1 else s.Integer(1) / v for k, v in rates.items()}
        strength = Z * sign * DRIVE / 7
        tensor = embed(strength * P * P.T)
        clean = readings(tensor, local)
        raw = readings(tensor + weyl(), local)
        assert raw != clean
        result, scalar, factors = infer(raw)
        assert scalar == 12 * local[0]
        assert all(factors[j] * local[0] == local[j] for j in local)
        assert result == strength * P * P.T
        assert result[:, 0] / result[0, 0] == P
        assert result[0, 1] / result[0, 2] == s.Rational(3, 4)
        assert sign * result[0, 1] > 0 and sign * result[0, 2] > 0
        # Neither ratio nor normalized tensor identifies absolute length.
        assert infer(readings(17 * (tensor + weyl()), local))[0] == result
        # The opposite overall drive predicts the same ratio and wrong sign.
        assert result != -strength * P * P.T
        assert result != 2 * strength * P * P.T


def test_direction_controls():
    unit = dict.fromkeys(i.DESIGN, s.Integer(1))

    def read(p):
        return infer(readings(embed(Z * DRIVE * p * p.T / 7) + weyl(), unit))[0]

    y = read(s.Matrix([1, 0, 1, 0]))
    assert y[0, 1] == 0 < y[0, 2]
    flipped = read(s.Matrix([1, -P[1], P[2], 0]))
    assert flipped[0, 1] / flipped[0, 2] == -s.Rational(3, 4)
    zero = read(s.zeros(4, 1))
    assert zero == s.zeros(4, 4)  # Both mixed terms vanish and the ratio is undefined.


def test_opposite_light_receipt():
    law = HERE.parents[5]
    saved = json.loads((law / "openwave/row_27/opposite_light.json").read_text())
    assert (
        saved["manifest"]
        == sha256(
            (law / "cloud/receipts/level202-r13952/manifest.json").read_bytes()
        ).hexdigest()
    )
    assert (
        saved["equal_sha256"]
        == sha256((HERE.parent / "matter/equal.json").read_bytes()).hexdigest()
    )
    assert abs(saved["multiplier_at_ideal_gain"] - float(Z * DRIVE / 21)) < 1e-16
    low, high = saved["active"]["X_over_Y"]
    assert 0.7455 < low < 0.75 < high < 0.7542
    for value, (centre, width) in zip(P[1:], saved["active"]["odd"], strict=True):
        assert abs(float(value) - centre) < width
    assert saved["mixed"]["X_over_Y"] is None
    assert saved["correlated"]["X_over_Y"][1] < 0.19


def test_resolution():
    matrix = C * i.matrix(False).inv()[:, 1:]
    scalar = sum((G[j, j] * matrix[5 * j, :] for j in range(4)), s.zeros(1, 20))
    assert i.row_norm(matrix) == s.Rational(7553, 153)
    assert i.row_norm(scalar) == s.Rational(482996, 3519)
    cx, cy = i.row_norm(matrix[1, :]), i.row_norm(matrix[2, :])
    assert (cx, cy) == (s.Rational(740, 51), s.Rational(987, 92))
    eps = s.Rational(5, 10**10)
    err = (cx + 3 * cy / 4) * eps / (Z * DRIVE * P[2] / 7 - cy * eps)
    assert 0 < err < s.Rational(281, 100000)


def test_trace_is_not_a_held_reading():
    # Radius units with Einstein source S and an extra isotropic component.
    a, b = s.symbols("a b")
    stress = a * P * P.T + b * G
    tau = (G * stress).trace()
    ric = stress + (3 - tau / 2) * G
    scalar = (G * ric).trace()
    assert scalar == 12 - 4 * b
    trace_normalized = 12 * ric / scalar - 3 * G
    assert (trace_normalized - a * P * P.T / (1 - b / 3)).applyfunc(
        s.cancel
    ) == s.zeros(4)
