"""Independent full-word replay of the local lottery and an active phase control."""

import json
import numpy as np
import sympy as s

from . import dual_meter as m
from . import held_pressure as h


def launches():
    v, g, a, b, ref, x, _, _ = h.experiment()
    left = g.inv() * v.T
    for sign in (-1, 0, 1):
        t = s.Rational(sign, 54)
        yield str(t), v * (ref + t * x) * left
    # P/9 + 4Z/9 in the five-dimensional singlet sector.
    yield "nearby", v * (s.eye(5) + (17 * ref - s.eye(5)) / 3) * left / 9


def test_accepted_moments_and_unused_control():
    data = json.loads(m.OUT.read_bytes())
    assert data == m.receipt()
    d = s.Matrix(
        [[int(w[i] == 1) - int(w[5 - i] == 1) for i in range(3)] for w in h.m.WORDS]
    )
    match = s.Matrix([int(w[2] == w[3]) for w in h.m.WORDS])
    one = s.ones(d.rows, 1)
    for name, rho in launches():
        row = data["steady_1/9"] if name == "nearby" else data["pressure_dial"][name]
        prob = rho.diagonal().T
        assert prob.dot(one) == 1 and min(prob) >= 0
        assert d.T * prob == s.zeros(3, 1)
        unused = match - one * match.dot(prob)
        for k, req in row["requests"].items():
            a = s.Matrix(list(map(s.Rational, req["lottery"])))
            yes = one * (1 - sum(map(abs, a))) / 2
            for i, c in enumerate(a):
                yes += abs(c) * (one + s.sign(c) * d[:, i]) / 2
            for w in (0, 1):
                # Add an orthogonal change to the pass probability without
                # changing any of the three conditional colour contrasts.
                arm = yes + w * unused / 20
                assert min(arm) >= 0 and max(arm) <= 1
                kept = prob.multiply_elementwise(arm)
                assert kept.dot(one) == s.Rational(1, 2)
                assert d.T * kept == 2 * m.REQUESTS[k] / 3
                excess = kept.dot(arm) - s.Rational(req["both_pass"])
                assert excess == w * prob.dot(unused.multiply_elementwise(unused)) / 400
                assert excess > 0 if w else excess == 0
        diff = s.Rational(row["difference"])
        if name in ("-1/54", "1/54"):
            assert -s.sign(s.Rational(name)) * diff > s.Rational(23, 10000)
        else:
            assert diff == 0


def test_immediate_phase_response_after_A():
    words = np.array(h.m.WORDS)
    identity = s.eye(len(words))

    def turn(i):
        return (
            np.eye(len(words)) + 1j * np.array(h.m.swap(identity, i, i + 1), float)
        ) / (1 + 1j)

    a, b = turn(1) @ turn(3), turn(0) @ turn(2) @ turn(4)
    d = (words[:, :3] == 1).astype(int) - (words[:, 5:2:-1] == 1)
    for name, rho in launches():
        before = a @ np.array(rho, complex) @ a.conj().T
        for i in (0, 2):
            for sign in (-1, 1):
                fired = b * np.exp(-1j * sign * np.pi * d[:, i] / 4)
                got = (fired @ before @ fired.conj().T).diagonal() @ d[:, 2]
                expected = (
                    0 if i == 0 else sign * (4 / 9 if name == "nearby" else 28 / 51)
                )
                assert abs(got - expected) < 1e-13


def test_four_fixed_determinant_trials():
    from . import dual_face as f

    d = s.Matrix(
        [[int(w[i] == 1) - int(w[5 - i] == 1) for i in range(3)] for w in h.m.WORDS]
    )
    one = s.ones(d.rows, 1)
    for face in f.FACES:
        signs = s.Matrix([1 if i in face else -1 for i in range(3)])
        for scale in f.HOLD:
            cols, weights = f.ensemble(*f.dial(scale), face)
            prob = cols.multiply_elementwise(cols) * s.Matrix(weights)
            # Commit the lottery from the proposed scale before examining the reports.
            price = s.Rational(17, 8) * (
                s.eye(3) / scale + (scale**2 - 1 / scale) * signs * signs.T / 3
            )
            seen = []
            for target in m.REQUESTS.values():
                a = price * target
                assert sum(map(abs, a)) < s.Rational(9, 10)
                pass_rate = (one + d * a) / 2
                accepts = prob.multiply_elementwise(pass_rate)
                assert one.dot(accepts) == s.Rational(1, 2)
                assert d.T * accepts == 2 * target / 3
                seen.append(pass_rate.dot(accepts))
            assert (
                seen[0] - seen[1]
                == s.Rational(17, 450) * (scale**2 - 1 / scale) * signs[2]
            )
            if scale != 1:
                assert abs(seen[0] - seen[1]) > s.Rational(88, 100000)
