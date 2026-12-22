"""Two phase differences on each outgoing hand from an opening record."""

import json
from pathlib import Path
from math import sin, pi, sqrt

import numpy as np

from ...chime import ports
from ...unison_knot import predict
from ...unison_loom import reader as field
from ...unison_reply import front, packet
from .. import acquire as A

HERE = Path(__file__).parent
SEED = 202612743
W = float(ports.N[1, 0] ** 2)
ANGLE = pi / 6
BEAT = ANGLE * (3 + sqrt(5)) / 2
SHIFTS = (0, -1, 1)
DELTA = 0.01
MODES = ("T8", "T18", "D8", "D18")
NATIVE = ("8", "18+", "18-")
SETTINGS = [(m, j) for m in MODES for j in SHIFTS] + [(m, 0) for m in NATIVE]


def delivery():
    return next(r for arm, _, r in A.load("fit") if arm == ("random", 0, 0, SEED, None))


def bases(info, t):
    words = front._words(info)[0]
    np.testing.assert_array_equal(words[[8, 18]], [[80, 58, 40], [22, 40, 40]])
    np.testing.assert_array_equal(t["lab"][0, [8, 18]], [[3, 18, 17], [8, 9, 13]])
    mesh = field.layout(info)
    x = (t["lo"][0] + t["hi"][0]) / 2
    z = (t["lo"][0] - t["hi"][0]) / 2
    incoming = z * np.sqrt((1 + 1 / (x * x + z * z)) / 3)

    def pulse(a, b, strict=False):
        (e,) = np.flatnonzero((mesh.pair == sorted((a, b))).all(axis=1))
        angle = z[e] / sqrt(3) if strict else incoming[e]
        return ports.pulse(int(mesh.port[e]), angle if a < b else -angle)

    v = np.zeros((5, 3), complex)
    v[:3, 0] = ports.N[1]
    v[:3, 1] = (np.array([1, 0, 0]) - ports.N[1, 0] * ports.N[1]) / sqrt(1 - W)
    v[3, 2] = 1
    v = predict._tick() @ v
    left = pulse(8, 17) @ pulse(18, 8) @ pulse(18, 8, True) @ v
    right = (
        pulse(18, 13)
        @ pulse(18, 9)
        @ pulse(8, 18)
        @ pulse(8, 18, True)
        @ pulse(8, 3)
        @ v
    )
    return left, right


def settings(pair, mode, j):
    """Return analyser 8, analyser 18, threshold site, optional prescribed sign at 8."""
    a, b, d = pair[0].T
    u, v, h = pair[1].T
    z = 1j * np.exp(-1j * j * DELTA)
    if mode == "T8":
        return (a + z * b) / sqrt(2), None, 8, 0
    if mode == "T18":
        return a, (u + z * v) / sqrt(2), 18, 1
    if mode == "D8":
        return (a + z * d) / sqrt(2), h, 18, 1
    if mode == "D18":
        return a, (u + z * h) / sqrt(2), 18, 1
    if mode not in NATIVE:
        raise ValueError(mode)
    return None, None, 8 if mode == "8" else 18, {"8": 0, "18+": 1, "18-": -1}[mode]


def curve(mode):
    if mode in ("T8", "T18"):
        return 0.25, sqrt(W * (1 - W)) / 2, ANGLE
    if mode == "D18":
        return (1 + W) / 4, sqrt(W) / 2, BEAT
    if mode == "D8":
        return 0.5, -sqrt(W) / (1 + W), BEAT
    raise ValueError(mode)


def probability(mode, j, loss):
    c, s, w = curve(mode)
    return c + s * sin(j * DELTA + w * loss)


def native(pair):
    def hand(q):
        a, b, d = q.T
        return np.column_stack((sqrt(W) * a + sqrt(1 - W) * b, d))

    m = hand(pair[0]) @ (np.array([[1, 1], [1, -1]]) / 2) @ hand(pair[1]).T
    x = predict.native(8).conj() @ m
    y = m @ predict.native(18).conj()
    p = float(np.vdot(x, x).real)
    joint = float(abs(predict.native(8).conj() @ y) ** 2)
    return {
        "8": p,
        "18+": joint / p,
        "18-": (float(np.vdot(y, y).real) - joint) / (1 - p),
    }


def forecast():
    i, t, _ = delivery()
    return dict(
        receipt=packet.digest(A.paths("fit")[0]),
        preparation=SEED,
        native=native(bases(i, t)),
        trials=[
            dict(
                mode=m,
                shift=j,
                full=probability(m, j, 0),
                short=probability(m, j, 0.01),
            )
            for m in MODES
            for j in SHIFTS
        ],
    )


if __name__ == "__main__":
    path = HERE / "forecast.json"
    data = forecast()
    if path.exists() and json.loads(path.read_bytes()) != data:
        raise ValueError("forecast changed")
    path.write_text(json.dumps(data, indent=2, allow_nan=False) + "\n")
