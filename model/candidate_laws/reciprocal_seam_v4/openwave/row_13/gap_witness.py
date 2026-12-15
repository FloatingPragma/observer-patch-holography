"""A guarded triple, two free outward transfers at each end and one unread bit."""

import json
from pathlib import Path

import numpy as np
from scipy.linalg import expm

from . import single_extension as m

OUT = Path(__file__).with_suffix(".json")
SCALE = 10**12


def guard(x):
    """One ternary reading. Report the side with three stocks or neither."""
    left = (x < 222).sum(axis=1)
    right = (x > 250).sum(axis=1)
    return np.where((left + right == 9) & ((left == 3) | (left == 6)), left, 0)


def tagged(side, slots):
    """Unnormalized right-even amplitudes. Keep the complete spectator index."""
    w, v, _ = m.d.free(side, slots)
    x, q = m.d.charge(w)
    v *= np.exp(-2j * m.d.price(x, q, side)[:, None, None] / 108)
    y, s = m.move(x, q, side)
    select = (guard(y) == 6) & (s == 1)
    live = select & np.any(v != 0, axis=(1, 2))
    assert np.all(y[live, -3:] == [353, 354, 355])
    assert np.all((q[live, -3:] == 1).sum(axis=1) == 2)
    guide, _ = m.d.t.f.panel(side)
    even = (np.eye(5) + guide.signs[4]) / 2
    remote, columns = np.unique(
        np.column_stack((y[live, :6], q[live, :6])), axis=0, return_inverse=True
    )
    weak = (q[live, -3:] != 1).argmax(axis=1)
    assert len(set(zip(weak, columns, strict=True))) == len(columns)
    a = np.zeros((3, len(remote), 5, 2), complex)
    a[weak, columns] = even @ v[live]
    return a.reshape(3, -1, 2)


def transfer(square_change):
    g = np.pi / 4
    h = np.hypot(g, square_change / 216)
    return (g * np.sin(h) / h) ** 2


def outward(side):
    """Effects in weak-seat order 353,354,355. The 354/355 contact runs at A."""
    weak = -3 if side == "N" else 0
    entering = -2 - weak
    left = np.array([weak, 1, 1])
    right = np.array([1, 1, weak])
    powers = (transfer((entering + left) ** 2 - entering**2) * transfer(right**2)) ** 2
    turn = np.eye(3, dtype=complex)
    fields = entering + 1 + np.array([weak, 1])
    turn[1:, 1:] = expm(
        -1j * (np.diag(fields**2) / 108 + np.pi / 4 * np.array([[1, -1], [-1, 1]]))
    )
    far = turn.conj().T @ np.diag(powers) @ turn
    tip = powers[2] * np.outer(turn[2].conj(), turn[2])
    return far, tip


def run(side, slots):
    a = tagged(side, slots)
    far, tip = outward(side)
    flag = np.diag([1, 1, -1])
    copied = (tip + flag @ tip @ flag) / 2

    def pilot(effect):
        b = a.reshape(-1, 2)
        applied = np.einsum("ij,jkl->ikl", effect, a).reshape(-1, 2)
        return m.d.t.facts(b.conj().T @ applied)

    return dict(
        guarded_right_even=pilot(np.eye(3)),
        both_extremes=pilot(far),
        weak_at_357=pilot(tip),
        weak_at_357_after_copy=pilot(copied),
        extreme_effect_eigenvalues=np.rint(SCALE * np.linalg.eigvalsh(far))
        .astype(int)
        .tolist(),
    )


def report():
    holders, slots = m.d.launch.n.chart()
    assert slots[350:358].tolist() == [2, 3, 1, 2, 1, 2, 3, 2]
    return dict(
        manifest=json.loads(m.OUT.read_bytes())["manifest"],
        guard=[holders[222], holders[250]],
        right_351_to_357=holders[351:358],
        opening=14,
        stops=[17, 21],
        scale=SCALE,
        **{side: run(side, slots) for side in "NP"},
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
