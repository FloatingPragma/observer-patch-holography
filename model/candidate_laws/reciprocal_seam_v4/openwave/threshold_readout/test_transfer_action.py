"""Check the held sign, companion offset and completeness of the terminal routes."""

import json
from pathlib import Path

import numpy as np

from . import transfer_action as m

DATA = json.loads(Path(m.__file__).with_suffix(".json").read_bytes())
UNIT = DATA["unit"]
ERR = 1.01e-10  # includes receipt rounding


def held():
    return np.einsum(
        "bqij,q,i,j->b",
        np.asarray(DATA["matched_end"]) / UNIT,
        [1, 1j],
        [1, -1],
        [1, -1],
    )


def test_held_charge_and_joint():
    m.verify(m.read(), DATA)
    assert DATA["counts"] == [0, 4, 8, 12, 128]
    assert DATA["held_layers"] == [[6, 2], [7, 1, 5], [4, 0], [3]]
    assert UNIT == 10**12
    target = held()[0].real
    assert -0.004561 < target < -0.004560
    for key in ("joint", "coarse"):
        row = DATA[key]
        score = 18 * np.dot(row["scales"], np.asarray(row["yes"]) / UNIT - 0.5)
        assert (18 * sum(row["scales"]) + 4) * ERR < 2e-6
        if key == "joint":
            assert abs(score - target) < 1e-8
        else:
            assert 0.22138 < score < 0.22140


def test_line_estimates_predict_held_shift():
    line = DATA["line"]
    z = 36 * line["scale"] * (np.asarray(line["yes"]) / UNIT - 0.5) @ [1, 1j]
    e = np.sqrt(2) * 36 * line["scale"] * ERR + 32e-9
    assert np.min(abs(z)) - e > 0.0026
    one = 2 * np.arcsin(e / 0.0026)
    assert 33 * one < np.pi and one / 32 < 0.000014
    initial = -np.angle(z[1] / z[0])
    angle = -np.angle(z[2] / z[0]) / 32
    assert max(abs(initial - angle)) < one
    np.testing.assert_allclose(angle, [-0.001375839, -0.002375839], atol=5e-8, rtol=0)
    shift = angle[0] - angle[1]
    ref, ctrl = held()
    assert 8 * np.sqrt(2) * ERR + 3 * 2 * 0.000014 * 0.00471 < 4e-7
    assert abs(ref) + 4 * np.sqrt(2) * ERR < 0.00471
    assert abs(ctrl - np.exp(3j * shift) * ref) < 1e-9
    assert abs(ctrl - ref) > 0.000014


def test_rank_and_unread_tag_on_unrelated_amplitudes():
    g = m.h.s.Guide()
    wires = m.match(g)
    n, p, slots, paired = wires
    assert set(slots) == set(range(9)) and np.count_nonzero(slots == 8) == 28
    sign = m.a.signs(g)
    rng = np.random.default_rng(872)
    x = rng.normal(size=(g.eye.shape[0], 2)) + 1j * rng.normal(size=(g.eye.shape[0], 2))
    x /= np.linalg.norm(x)
    a, b = [
        sign.T @ x.reshape(-1, 5, 2)[index].reshape(-1, 2) for index in (n, p[paired])
    ]
    raw = m.ports(g, wires, x, sign[:5, :5].toarray())
    got = np.einsum("qkij,q,j->ki", raw, [1, 1j], [1, -1])
    np.testing.assert_allclose(got, 2 * a.conj() * b, atol=1e-16, rtol=0)
    # Unread copy of the boundary charge destroys the entire interference.
    keep = np.repeat(g.data[0][:, 9] == 4, 5)
    dephased = sum(
        m.ports(g, wires, x * mask[:, None], sign[:5, :5].toarray())
        for mask in (keep, ~keep)
    )
    np.testing.assert_array_equal(dephased[..., 0], dephased[..., 1])
    np.testing.assert_allclose(dephased.sum(-1), raw.sum(-1), atol=1e-16, rtol=0)
