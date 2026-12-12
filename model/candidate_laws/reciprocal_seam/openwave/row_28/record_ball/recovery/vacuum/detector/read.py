"""A four-input certificate for the two-sample flagged colour reader."""

from hashlib import sha256
import json
from math import pi
from pathlib import Path

import numpy as np
import sympy as sp

from .. import read as vacuum

ref, ball = vacuum.ref, vacuum.ball
HERE = Path(__file__).resolve().parent
Q = sp.Rational
OPEN = sp.eye(2) / 2
BRIGHT = sp.eye(2) * Q(3, 8)
DARK = (sp.diag(Q(3, 8), 0), sp.diag(0, Q(3, 8)), sp.ones(2) * Q(3, 16))


def pair(initial, loss):
    sample = sp.diag(initial - loss, loss)
    return sp.kronecker_product(sample, sample)


def projector(v):
    w = sp.Matrix(v)
    return w * w.H / (w.H * w)[0]


def certificate():
    """Exact rational operators on flag-colour ⊗ flag-colour."""
    dark = [pair(OPEN, rejected) for rejected in DARK]
    bright = pair(OPEN, BRIGHT)
    transfer = sp.zeros(16, 4)
    for j, i in enumerate((10, 11, 14, 15)):
        transfer[i, j] = 1
    p = transfer * projector([0, 1, -1, 0]) * transfer.T
    assert p * p == p and p.trace() == 1
    h = sum(dark, sp.zeros(16))
    assert h.rank() == 15 and h * p == sp.zeros(16)
    assert (bright * p).trace() == Q(9, 64)
    m = Q(9, 64) * (1 - sp.sqrt(2) / 2)
    assert all(sp.simplify(v - m).is_nonnegative for v in h.eigenvals() if v != 0)
    assert m in {sp.expand(k) for k in h.eigenvals()}
    assert set(bright.eigenvals()) == {Q(1, 64), Q(3, 64), Q(9, 64)}
    # Drop one zero at a time. The other two and the bright click
    # admit a symmetric line with a different response on the omitted input.
    omitted = []
    for i, ray in enumerate(((-2, 1, 1, 0), (0, 1, 1, -2), (0, 1, 1, 0))):
        q = transfer * projector(ray) * transfer.T
        clicks = [(state * q).trace() for state in dark]
        assert all((hit > 0) == (j == i) for j, hit in enumerate(clicks))
        assert (bright * q).trace() == Q(9, 64)
        omitted.append(str(clicks[i]))
    return dict(
        rank=h.rank(),
        least_positive_eigenvalue=str(m),
        omitted_zero_alternative_clicks=omitted,
    )


def interval(prefix, steps, power, initial, loss):
    """Use actual filtered branches and a sharp output order after the exchange."""
    state = ref.prepare()
    for tag, k in prefix:
        state = ref.visit(state, tag, pi / k)[ref.A]
    rho = ref.home(state)[:2, :2]
    active = rho.trace().real
    lost = []
    for tag, k in steps:
        out = ref.visit(state, tag, pi / k)
        state = out[ref.A]
        lost.extend(ref.home(w)[:2, :2] for w in out[1:])
    g = np.linalg.matrix_power(ref.ports()[1], power)[:2, :2]

    def turn(m):
        return g @ m @ g.conj().T / active

    kept = turn(ref.home(state)[:2, :2])
    losses = [turn(m) for m in lost]
    rejected = sum(losses)
    np.testing.assert_allclose(kept + rejected, turn(rho), rtol=0, atol=1e-12)
    np.testing.assert_allclose(
        kept + rejected, np.array(initial, float), rtol=0, atol=1e-12
    )
    np.testing.assert_allclose(rejected, np.array(loss, float), rtol=0, atol=1e-12)
    pulse = ball.exchange(pi / 2) @ np.kron(np.diag([1, 1j]), np.eye(2))
    hits = sum(
        (pulse @ np.kron(a, b) @ pulse.conj().T)[1, 1] for a in losses for b in losses
    )
    assert abs(hits - float(loss.det())) < 1e-12
    # On other copies use only the three signed sums and rejection flag rate.
    v = vacuum.rec.signs(rejected)
    assert abs(4 * hits - (rejected.trace() ** 2 - v @ v)) < 1e-12
    return dict(
        prefix=prefix,
        steps=steps,
        turns=power,
        active_before=ball.rounded(active),
        conditional_rejected=str(loss.trace()),
        signed_sums=ball.vector(v),
        both_rejected_and_order_01=str(loss.det()),
    )


def read():
    prior = vacuum.HERE / "record.json"
    src = json.loads(prior.read_bytes())
    assert src == vacuum.read()
    first = [["j", 3]]
    halves = [["j", 4], ["b", 4]]
    dark = [
        interval([], first, k, OPEN, rejected)
        for k, rejected in zip([0, 2, 1], DARK, strict=True)
    ]
    bright = interval([], first + [["b", 3]], 0, OPEN, BRIGHT)
    held = dict(
        unequal=interval([], first + [["b", 6]], 0, OPEN, sp.diag(Q(3, 8), Q(1, 8))),
        equal=interval([], halves, 0, OPEN, sp.eye(2) / 4),
        stationary=interval(
            first, halves, 0, sp.diag(Q(1, 5), Q(4, 5)), sp.diag(Q(1, 10), Q(2, 5))
        ),
    )
    return dict(
        release=src["release"],
        manifests=src["manifests"],
        path=src["path"],
        vacuum_sha256=sha256(prior.read_bytes()).hexdigest(),
        steps_unit="pi divided by the second entry",
        dark=dark,
        bright=bright,
        certificate=certificate(),
        held=held,
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Require audit assertions")
    print(json.dumps(read(), indent=2))
