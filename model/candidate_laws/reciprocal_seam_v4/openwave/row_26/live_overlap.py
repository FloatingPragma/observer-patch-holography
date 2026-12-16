"""Single-copy joint protocol at two adjacent receivers, across one live write."""

import json
from math import log
from pathlib import Path

import numpy as np

from ..row_23 import neutral_balance as n
from . import crossing_bit as bit
from . import exterior_pair as pair

OUT = Path(__file__).with_suffix(".json")
BLANK = [13, 6, 6, 3, 7, 2, 2, 1]


def questions(reflected=False):
    """Every answer is retained. Later projectors act after B."""
    a, p, b = n.P[::-1][:3] if reflected else n.P[:3]
    return np.stack(
        [
            n.pull(n.B, x @ y @ z @ x)
            for x in (n.ID - p, p)
            for y in (n.ID - a, a)
            for z in (n.ID - b, b)
        ]
    )


def triple(a, b):
    """Three times the nonsymmetric central projection."""
    even = n.ID - a
    w = 3 * a + 4 * even @ b @ even
    assert np.array_equal(4 * a @ b @ a, a)
    assert np.array_equal(4 * b @ a @ b, b)
    assert np.array_equal(w @ w, 3 * w)
    assert np.array_equal(w @ a, 3 * a) and np.array_equal(w @ b, 3 * b)
    assert np.array_equal(w, 4 * (a + b - a @ b - b @ a))
    return w


def certify():
    """Exact effects on the whole matched family, in dyadic coordinates."""
    c, b = (bit.exact_rows([n.P[i]]) for i in (2, 1))
    total = bit.exact_rows([n.Q])
    assert total == 2 * c + 4 * b
    for reflect in (False, True):
        obs = questions(reflect)
        assert np.array_equal(sum(obs), n.ID)
        assert np.array_equal(2 * np.trace(obs, axis1=1, axis2=2), BLANK)
        outside, first, inside = n.P[::-1][:3] if reflect else n.P[:3]
        assert np.array_equal(sum(obs[4:]), first)
        assert np.array_equal(n.B @ first, first @ n.B)
        assert bit.exact_rows([sum(obs[4:])]) == b
        for other, idx, target in [
            (outside, [2, 3], -20 * c + 15 * b),
            (inside, [1, 3], 14 * c - 6 * b),
        ]:
            eo = sum(obs[idx])
            mixed3 = triple(first, other)
            assert np.array_equal(3 * first + 4 * eo, n.pull(n.B, mixed3))
            assert np.trace(mixed3) == 36
            assert bit.exact_rows([n.pull(n.B, mixed3)]) == target
            assert bit.exact_rows([mixed3]) == target
        outside_eo = bit.exact_rows([obs[2] + obs[3]])
        inside_eo = bit.exact_rows([obs[1] + obs[3]])
        assert 52 * b - 4 * outside_eo == 10 * total
        assert 37 * b + 4 * inside_eo == 7 * total


def read(change):
    b = sum(change[4:])
    outer, inner = change[2] + change[3], change[1] + change[3]
    u, v = b + 4 * outer / 3, b + 4 * inner / 3
    q2 = (52 * b - 4 * outer) / 10
    q3 = (37 * b + 4 * inner) / 7
    return dict(
        b=b,
        outer=outer,
        inner=inner,
        U=u,
        V=v,
        Q2=q2,
        Q3=q3,
        pooled=(34 * u + 55 * v) / 15,
    )


def word_weights():
    a, b = log(19 / 3) / 4, 3 * log(19 / 9) / 4
    # K_j = a b_cross + b W_j.
    m = np.array([[-20 * b / 3, a + 5 * b], [14 * b / 3, a - 2 * b]])
    return np.linalg.solve(m.T, [2, 4])


def compare():
    effects = questions()
    out = {}
    for name, d in pair.differences().items():
        trials = []
        for t in (pair.LOW, pair.HIGH):
            rho = pair.arm(d, t)
            p = np.einsum("aij,ji->a", effects, rho).real
            assert min(p) >= 0 and abs(sum(p) - 1) < 1e-11
            trials.append(p)
        y = read(trials[1] - trials[0])
        expected = float(pair.bounds(d)[1])
        for field in ("Q2", "Q3", "pooled"):
            assert abs(y[field] - expected) < 1e-10
        out[name] = dict(
            probabilities=np.round(trials, 13).tolist(),
            estimates={k: round(float(v), 13) for k, v in y.items()},
        )
    return out


def receipt():
    certify()
    inputs = json.loads(bit.INPUTS.read_text())
    return dict(
        manifest=inputs["manifest"],
        sources=inputs["sources"],
        order=["23 before B", "12 after B", "34 after B"],
        blank_out_of_40=BLANK,
        word_weights=word_weights().round(12).tolist(),
        results=compare(),
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(receipt(), indent=2) + "\n")
