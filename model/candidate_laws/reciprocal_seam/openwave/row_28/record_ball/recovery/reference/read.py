"""An internal colour reference at observer 0 on the recovery path."""

import argparse
from functools import cache
from hashlib import sha256
import json
from math import asin, log, pi, sqrt
from pathlib import Path

import numpy as np

from .. import read as parent

HERE = Path(__file__).resolve().parent
ball, js = parent.ball, parent.channel.js
rnd, vector = ball.rounded, ball.vector
A, B, R = range(3)
ID = np.eye(3, dtype=complex)
ATOL = 1e-12


@cache
def ports():
    """Certify the three colour matrices in the exact registered port frame."""
    p, opposite = js.turns()
    assert opposite[1] == 2 and opposite[4] == 7
    length = (js.Z**12 - js.Z**-12) / js.I
    a = js.matrix([[-js.PHI], [1], [0], [0], [0]]).scalarmul(length**-1)
    b = js.matrix([[0], [0], [1], [0], [0]])
    r = js.matrix([[1], [js.PHI], [0], [0], [0]]).scalarmul(length**-1)
    assert length**2 == 1 + js.PHI**2

    def turn(i):
        return js.pulse(p[i], 5) ** 3

    def antipodes(i):
        h, k = p[i]
        other, m = p[opposite[i]]
        total = js.direct_sum(h + other, -k - m)
        assert js.zero_flux(total) == total
        assert h * other == other * h and k * m == m * k
        return turn(i) ** 2 * turn(opposite[i]) ** 2

    v, g, j = antipodes(1), turn(1), antipodes(4)
    assert v * a == -a and v * b == -b and v * r == r
    c = (1 + js.I) / 2
    assert (
        g * a == (a + b).scalarmul(c) and g * b == (b - a).scalarmul(c) and g * r == r
    )
    x, y = js.FIELD(3) / 5, js.FIELD(4) / 5
    assert j * a == a.scalarmul(x) + r.scalarmul(y) and j * b == -b
    assert j * r == a.scalarmul(y) - r.scalarmul(x)
    c = (1 + 1j) / 2
    return (
        np.diag([-1, -1, 1]),
        np.array([[c, -c, 0], [c, c, 0], [0, 0, 1]]),
        np.array([[3, 0, 4], [0, -5, 0], [4, 0, -3]]) / 5,
    )


@cache
def swap(flux):
    """Run the electric swap on all pairs before using a common colour frame."""
    assert tuple(ball.CHARGE_THIRDS[1:4]) == (1, 1, 1)
    s = np.zeros((9, 9))
    for x, y in np.ndindex(3, 3):
        term = ball.swap_term(x + 1, y + 1, flux)
        assert term.collar is None and term.flux == flux
        s[3 * (term.left - 1) + term.right - 1, 3 * x + y] = term.amplitude
    return s


def exchange(h):
    s = swap(0)
    return (np.eye(9) + s + np.exp(-1j * h) * (np.eye(9) - s)) / 2


def echo(h, pulse=True):
    v, _, _ = ports()
    u = exchange(h)
    return u.conj().T @ np.kron(v if pulse else ID, ID) @ u


def prepare():
    """Axes a,b,j. The last two hold the purification."""
    seed = np.kron(ID[R], np.kron(ID[A], ID[B]))
    split = np.kron(exchange(2 * asin(1 / sqrt(3))), ID)
    route = np.kron(ID, swap(0))
    select = np.kron(echo(pi / 4), ID)
    return (select @ route @ split @ seed).reshape(3, 3, 3)


def visit(state, axis, h, probe=A, pulse=True):
    """Route b to j if necessary. Read the neighbouring probe and route back."""
    route = np.kron(ID, swap(0) if axis == "b" else np.eye(9))
    aligned = (route @ state.ravel()).reshape(9, 3)
    out = np.kron(aligned, ID[probe]) @ echo(h, pulse).T
    return [
        (route.T @ leaf.ravel()).reshape(3, 3, 3)
        for leaf in out.reshape(9, 3, 3).transpose(2, 0, 1)
    ]


def home(psi):
    x = psi.reshape(3, -1)
    return x @ x.conj().T


def read_home(rho, blocked=False):
    """Joint frequencies per original trial. No exposure supplied to the reader."""
    _, g, j = ports()
    result = {}
    for key, frame in [("A", ID), ("B", g @ g), ("H", g)]:
        table = frame.conj().T @ rho @ frame
        gate = ID if blocked else j
        joint = table.diagonal().real[:, None] * np.abs(gate.T) ** 2
        left, right = joint[A, R], joint[R, A]
        gap = log(right / left) if min(left, right) > ATOL else None
        result[key] = dict(
            to_reference=rnd(left),
            from_reference=rnd(right),
            gap=rnd(gap) if gap is not None else None,
        )
    return result


def interference():
    """Conditional on a sharp reference start in any of the three frames."""
    _, _, gate = ports()
    transition = np.abs(gate) ** 2
    return dict(
        two_drives=rnd(abs((gate @ gate)[A, R]) ** 2),
        with_middle_reading=rnd((transition @ transition)[A, R]),
    )


def trial(state, steps, probe=A, pulse=True):
    losses = []
    start = home(state)
    for axis, h in steps:
        parts = visit(state, axis, h, probe, pulse)
        state = parts[probe]
        losses.extend(home(x) for k, x in enumerate(parts) if k != probe)
    rho = home(state)
    np.testing.assert_allclose(rho + sum(losses), start, atol=ATOL, rtol=0)
    np.testing.assert_allclose(rho, np.diag(rho.diagonal()), atol=ATOL, rtol=0)
    return dict(
        steps=[[axis, rnd(h / pi)] for axis, h in steps],
        kept=vector(rho.diagonal().real),
        rejected=[vector(x.diagonal().real) for x in losses if x.trace().real > ATOL],
        transitions=read_home(rho),
    )


def record(root=None):
    path = parent.HERE / "record.json"
    src = json.loads(path.read_bytes())
    current = ball.path(root)
    assert all(src[k] == v for k, v in current.items())
    _, a, b, j = src["sites"]
    w = src["reserve"][0]
    flux = {(x, y): f for x, y, f in src["fields"]}
    for x, y in ((a, b), (b, j), (j, w)):
        f = flux[tuple(sorted([x, y]))] * (1 if x < y else -1)
        assert np.array_equal(swap(f), swap(0))
    state = prepare()
    np.testing.assert_allclose(home(state), ID / 3, rtol=0, atol=ATOL)
    first = [("j", pi / 3)]
    split = [("j", pi / 4)] * 2
    complete = [*first, ("b", pi / 3)]
    trials = {
        key: trial(state, steps)
        for key, steps in [
            ("opening", []),
            ("first", first),
            ("gentle", [("j", pi / 6)]),
            ("balanced", complete),
            ("split", split),
            ("stationary_half", first + [("j", pi / 4), ("b", pi / 4)]),
            ("terminal", [("j", pi / 2)]),
        ]
    }
    return dict(
        release=src["release"],
        manifests=src["manifests"],
        ports=src["ports"],
        recovery_sha256=sha256(path.read_bytes()).hexdigest(),
        path=[a, b, j, w],
        shots="exact probabilities in simulated follow-up",
        steps_unit="pi",
        trials=trials,
        omit_filter_pulse=trial(state, first, pulse=False),
        reversed_probe=trial(state, first, probe=R),
        blocked=read_home(home(state), True),
        coherence=interference(),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--mounted", type=Path)
    print(json.dumps(record(parser.parse_args().mounted), indent=2, allow_nan=False))
