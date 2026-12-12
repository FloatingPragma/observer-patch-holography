"""Four stationary colour readings and a fixed-duty control at observer 0."""

from hashlib import sha256
from itertools import product
import json
from math import log, pi, sqrt
from pathlib import Path

import numpy as np

from .. import read as rec
from ..reference import read as ref
from ..ports import read as port

HERE = Path(__file__).resolve().parent
A, B, R = ref.A, ref.B, ref.R
ball, js = rec.ball, ref.js
rnd = ball.rounded
DIRS = [v for v in product((1, -1), repeat=3) if np.prod(v) == 1]


def drive(signs):
    """Signed pi/6 exposures on each antipode. Check the exact three-colour action."""
    assert len(signs) == 6 and set(signs) <= {-1, 1}
    p, opposite = js.turns()
    v = js.chain(js.pulse(p[i], 5 * s) for i in (1, opposite[1]) for s in signs)
    a, b, r = (
        [[-js.PHI], [1], [0], [0], [0]],
        [[0], [0], [1], [0], [0]],
        [[1], [js.PHI], [0], [0], [0]],
    )
    for x, e in ((a, sum(signs)), (b, sum(signs)), (r, 0)):
        assert v * js.matrix(x) == js.matrix(x).scalarmul(js.Z ** (5 * e))
    return np.diag([np.exp(1j * pi * sum(signs) / 6)] * 2 + [1])


def visit(state, axis, h, v):
    """Return the retained amplitudes and account for all discarded branches."""
    u = ref.exchange(h)
    echo = u.conj().T @ np.kron(v, ref.ID) @ u
    route = np.kron(ref.ID, ref.swap(0) if axis == "b" else np.eye(9))
    source = (route @ state.ravel()).reshape(9, 3)
    parts = np.kron(source, ref.ID[A]) @ echo.T
    out = [
        (route.T @ y.ravel()).reshape(3, 3, 3)
        for y in parts.reshape(9, 3, 3).transpose(2, 0, 1)
    ]
    np.testing.assert_allclose(
        sum(ref.home(y) for y in out), ref.home(state), rtol=0, atol=1e-12
    )
    return out[A], rnd(sum(np.vdot(y, y).real for y in out[1:]))


def decode(state):
    # Transfer the A,R tag into the opposite order. Both active home
    # colours now have j=R and the reference has j=A.
    p = np.kron(ref.ID[[A, R, B]], ref.ID[[A, R, B]])
    turn = p.T @ port.isolate(pi / 2) @ p
    x = (np.kron(ref.ID, turn) @ state.ravel()).reshape(3, 3, 3)
    g = x[:2, :2, R]
    assert abs(np.linalg.norm(x[:, :, A]) ** 2 - 1 / 3) < 1e-12
    np.testing.assert_allclose(
        ball.marginal(g), ref.home(state)[:2, :2], rtol=0, atol=1e-12
    )
    return g * sqrt(3 / 2)


def orient(axis):
    n = np.asarray(axis) / sqrt(3)
    _, frame = np.linalg.eigh(sum(s * a for s, a in zip(n, ball.PAULI)))
    return frame


def survey(state):
    # Use the same selected frame on both appointments. Rotation on a
    # commutes with the earlier remote filtering and tag decoding.
    g = decode(state)
    u = np.vdot(g, g).real
    out = []
    for axis in DIRS:
        w = orient(axis) @ g
        x = rec.signs(ball.marginal(w)) / u
        np.testing.assert_allclose(
            x, 3 * np.asarray(axis) / (5 * sqrt(3)), rtol=0, atol=1e-12
        )
        hand = ball.calibrated(w / sqrt(u), rec.REF)
        # Align to the common hand frame. An early erasure preserves
        # its populations, so compare both readings in that frame.
        left, _, right = np.linalg.svd(w)
        aligned = (
            left.conj().T @ (w / sqrt(u)) @ right.conj().T @ np.array([[0, 1], [1j, 0]])
        )
        erased = ball.twin(aligned, erase=True, n=1)[0] / rec.REF
        assert abs(hand - 4 / 5) < 1e-12 and abs(erased) < 1e-12
        out.append(
            dict(axis=list(axis), x=ball.vector(x), hand=rnd(hand), erased=rnd(erased))
        )
    return dict(active_fraction=rnd(u), j_reference=rnd(2 * u / 3), directions=out)


def centre(v):
    state = ref.prepare()
    reports = []
    for _ in range(2):
        rejected = []
        for axis in ("j", "b"):
            state, loss = visit(state, axis, pi / 4, v)
            rejected.append(loss)
        r = ref.home(state)
        assert abs(r[A, A] - r[B, B]) < 1e-12
        reports.append(
            dict(
                rejected=rejected,
                transitions=ref.read_home(r),
                fraction=rnd(3 * r[A, A].real),
            )
        )
    return reports


def read():
    path = ref.HERE / "record.json"
    src = json.loads(path.read_bytes())
    assert ref.record() == src
    plus = drive([1] * 6)
    changed = drive([1] * 4 + [-1] * 2)
    np.testing.assert_allclose(plus, ref.ports()[0], atol=1e-12, rtol=0)
    state = ref.prepare()
    state, loss = visit(state, "j", pi / 3, plus)
    start = survey(state)
    losses = [loss]
    for axis in ("j", "b"):
        state, loss = visit(state, axis, pi / 4, plus)
        losses.append(loss)
    end = survey(state)
    assert (
        ref.read_home(ref.home(state))
        == src["trials"]["stationary_half"]["transitions"]
    )
    assert start["active_fraction"] == 5 / 8 and end["active_fraction"] == 5 / 16
    first, second = centre(plus), centre(changed)
    assert [x["fraction"] for x in first] == [1 / 2, 1 / 4]
    assert [x["fraction"] for x in second] == [7 / 8, 49 / 64]
    return dict(
        release=src["release"],
        manifests=src["manifests"],
        ports=src["ports"],
        reference_sha256=sha256(path.read_bytes()).hexdigest(),
        path=src["path"],
        hand=ball.path(None)["sites"][0],
        preparation="simulated on the enrolled contacts",
        rejected=losses,
        start=start,
        end=end,
        centre_all_positive=first,
        centre_two_reversed=second,
        required_duration_ratio=rnd(log(2) / log(8 / 7)),
        conditional_lambda_c2_T2=rnd(3 * log(2) ** 2),
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable audit assertions")
    print(json.dumps(read(), indent=2))
