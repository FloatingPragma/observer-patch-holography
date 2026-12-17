"""One-wing exposure, its directional time moment and a finite idle control."""

import json

from flint import acb, arb, ctx
from sympy import I, Matrix, diag, expand, eye, simplify, symbols, trace

from . import two_port as p


def test_angular_time_identity():
    # Common balanced fields. q=1/(2g) comes from differentiating the active turn.
    l, q = symbols("l q", real=True)
    r, t = (1 - I) / 2, (1 + I) / 2
    inner = Matrix([[r, t, 0], [t, r, 0], [0, 0, 1]])
    outer = Matrix([[1, 0, 0], [0, r, t], [0, t, r]])
    U = outer * inner
    active = Matrix(
        [
            [0, 0, 0],
            [0, -I * r / 2 + t * q, -I * t / 2],
            [0, -I * t / 2, -I * r / 2 - t * q],
        ]
    )
    Q = diag(0, 1, 1)
    T = active * inner - I * l * U * diag(0, 0, 1)
    K = Q * U
    S = Matrix([[1, 0, 0], [0, 5, 1 + I], [0, 1 - I, 5]])
    B = (1 - I) * (2 * l + 2 * q + 1) / 2
    G = Matrix(
        [[0, 0, 0], [0, -2 * I * (l + 1), B], [0, -B.conjugate(), -I * (2 * l + q + 2)]]
    )
    assert (U.H * U - eye(3)).applyfunc(expand).is_zero_matrix
    assert (S - eye(3) - K * S * K.H).applyfunc(expand).is_zero_matrix
    assert (G - Q * T * U.H * Q - K * G * K.H).applyfunc(expand).is_zero_matrix
    assert simplify(trace(U.H * T) + I * (1 + l)) == 0
    assert simplify(trace(S * U.H * T + G) + I * (8 + 9 * l + 2 * q)) == 0


def fourth(d, l):
    """Outer block and full first-return amplitude on one wing at visit 4."""
    i = acb(0, 1)
    g = arb.pi() / 4
    x = -2 * arb(d) / 27
    r, t = (1 - i) / 2, (1 + i) / 2
    w = (g * g + x * x / 4).sqrt()
    u = (-i * (g + x / 2)).exp()
    a = u * (w.cos() + i * x * w.sin() / (2 * w))
    b = u * i * g * w.sin() / w
    c = u * (w.cos() - i * x * w.sin() / (2 * w))
    z = (-i * x * l).exp()
    direct = r * r * a**3
    once = 2 * r * a * b * b
    twice = c * b * b
    amp = t * t * (direct + z * once + z * z * twice)
    slope = -i * x * t * t * (z * once + 2 * z * z * twice)
    upper = abs(t * t) * (abs(direct) + abs(once) + abs(twice))
    return amp, slope, upper


def test_integer_pilot_and_alias():
    data = json.loads(p.OUT.read_bytes())
    n = data["attempts"]
    assert n == 2**20
    samples = []
    for row in data["runs"]:
        left, right, sign = row["bd"], row["hj"], row["sign"]
        if (left, right) not in {(0, 2), (2, 0)}:
            continue
        [(yes, no, lost)] = [
            (y, z, b) for k, axis, y, z, b in row["analysers"] if (k, axis) == (4, "X")
        ]
        assert yes + no + lost == n
        samples.append((yes - no) * sign * (1 if right else -1))
        # Use the native full six-home replay as a separate check on the signed reader.
        returns, _, gates = p.flight(left, right, sign)
        positive, negative = p.observe(gates, returns[3], "X")
        assert (
            -0.056660 < (positive - negative) * sign * (1 if right else -1) < -0.056658
        )
    assert sorted(samples) == [-59394, -59141, -58840]
    with ctx.workprec(192):
        f = fourth(0, 1)[0].conjugate()

        def x(l):
            return -(f * fourth(2, l)[0]).imag

        assert arb("-.029537") < x(0) < arb("-.029536")
        assert arb("-.056660") < x(1) < arb("-.056658")
        assert x(1 + 27 * arb.pi()).overlaps(x(1))
        for k in range(8):
            interval = arb(2 * k + 1, 1) / 8
            assert -(f * fourth(2, interval)[1]).imag < 0
        assert (abs(f) ** 2 + fourth(2, 1)[2] ** 2) / 2 < arb(".20")
        sample = arb(sum(samples)) / (3 * n)
        eps = arb(".0016")
        fail = 2 * (-3 * n * eps**2 / (2 * (arb(".20") + 2 * eps / 3))).exp()
        assert fail < arb("1e-7")
        assert x(arb(".92")) > sample + eps + arb("1e-10")
        assert x(arb("1.06")) < sample - eps - arb("1e-10")
