"""Read the four exchange strengths from endpoint histories on live bridges."""

from fractions import Fraction as F
from hashlib import sha256
import json
from math import asin, pi, sin, sqrt
from pathlib import Path

import numpy as np

from ..row_26 import boundary_signals, lag_reserve, shared_relays, volume_control

m = boundary_signals.oc.m
OUT = Path(__file__).with_suffix(".json")
UNIT = 10**10
NATIVE = (1.0,) * 4
MATCH = np.indices((3,) * 5).reshape(5, -1) == 0


def launch(rho, end, tag):
    """Mark one named colour or send a uniform blank, preserving other marginals."""
    rest = boundary_signals.discarded(rho, end)
    ray = np.diag([1, 0, 0]) if tag else np.eye(3) / 3
    return np.kron(ray, rest) if end == 0 else np.kron(rest, ray)


def trace(rho, side, lengths=NATIVE, record=True):
    """Propagate the signed and blank trials separately including every mark."""
    result = []
    end = 4 * side
    for tag in (False, True):
        x = launch(rho, end, tag)
        probs = []
        for n in range(7):
            for edge in range((n + side) % 2, 4, 2):
                if record:
                    yes = MATCH[edge]
                    x = x * (yes[:, None] == yes)
                axis = m.SWAPS[edge]
                angle = lengths[edge] * pi / 4
                a, b = np.cos(angle), 1j * np.sin(angle)
                x = a * x + b * x[axis]
                x = a * x - b * x[:, axis]
            probs.append(MATCH @ x.diagonal().real)
        result.append(probs)
    return np.asarray(result)


def propagate(p, n):
    """Predictions using only local exchange probabilities, left launch."""
    x = [1] + [0] * len(p)
    for k in range(n):
        for j in range(k % 2, len(p), 2):
            d = p[j] * (x[j] - x[j + 1])
            x[j] -= d
            x[j + 1] += d
    return x


def recover(values):
    """One endpoint, odd-count normalized return contrasts in order."""
    p = []
    forward = 1
    for k, y in enumerate(values):
        if not forward:
            raise ValueError("earlier edge closed")
        expected = propagate(p, 2 * k + 1)[0]
        p.append((expected - y) / forward**2)
        forward *= p[-1]
    return p


def infer(returns, err):
    """Enclose the first two exchange probabilities from one endpoint."""
    x, y = returns
    lo, hi = x - err, x + err
    assert 0 < lo < hi < 1 and y - err > hi * hi
    return [
        (1 - hi, 1 - lo),
        (
            1 - (y + err - lo * lo) / (1 - hi) ** 2,
            1 - (y - err - hi * hi) / (1 - lo) ** 2,
        ),
    ]


def duration(p):
    return 4 * asin(sqrt(p)) / pi


def trial(rho, a, lengths=NATIVE):
    out = []
    for side, x in enumerate((rho, a @ rho @ a.conj().T)):
        raw = trace(x, side, lengths)
        unmarked = trace(x, side, lengths, False)
        diff = (raw[1] - raw[0]) * 1.5
        p = recover(diff[::2, 4 * side])
        if side:
            p.reverse()
        assert (
            np.max(np.abs(np.array(p) - np.sin(np.array(lengths) * pi / 4) ** 2))
            < 1e-11
        )
        assert np.max(abs(diff[:3, 4 - 4 * side])) < 1e-13
        assert abs(diff[3, 4 - 4 * side] - np.prod(p)) < 1e-11

        def pack(x):
            return np.rint(np.asarray(x) * UNIT).astype(int).tolist()

        out.append(
            dict(
                elapsed_start=side,
                origin=pack(raw[:, ::2, side * 4]),
                far=pack(raw[:, :4, 4 - side * 4]),
                recovered=pack(p),
                middle=pack(raw[:, 1, 2]),
                unmarked_middle=pack(unmarked[:, 1, 2]),
                unmarked_far=pack(unmarked[:, 3, 4 - side * 4]),
            )
        )
    return out


def read():
    h = lag_reserve.OUT.read_bytes()
    geom = volume_control.OUT.read_bytes()
    prior = json.loads(h)
    chart = shared_relays.preparation(4)
    assert chart == prior["chart"]
    assert chart["holders"] == [291, 290, 481, 483, 480]
    assert chart["priorities"] == [21, 24, 1, 2] and all(chart["bridges"])
    states, (a, _) = boundary_signals.sr.inputs()
    bank = boundary_signals.lines()[0]
    w = prior["through_lag"][2]["rival"]
    rival = np.tensordot(np.asarray(w) / prior["scale"], bank, axes=1)
    volume = json.loads(geom)
    weak = volume["trials"][1]
    assert weak["fraction"] == 0.01
    shift = weak["proper_radius"] / volume["unit"] - 1
    angle = 1 + 2 * shift
    other = duration(0.25 / sin(angle * pi / 4) ** 2)
    trials = {
        name: trial(x, a)
        for name, x in [
            ("reference", states["reference"]),
            ("one_percent", states["one_percent"]),
            ("uniform", states["uniform"]),
            ("lag_two", rival),
        ]
    }
    controls = {}
    for name, lengths in [
        ("compensated", (1, angle, other, 1)),
        ("folded", (1, 3, 1, 1)),
    ]:
        controls[name] = dict(
            duration_units=list(lengths),
            readings=trial(states["reference"], a, lengths),
        )
    x, y = infer((F(1, 2), F(3, 8)), F(3, 10**6))
    return dict(
        chart=chart,
        lag_reserve_sha256=sha256(h).hexdigest(),
        volume_control_sha256=sha256(geom).hexdigest(),
        unit=UNIT,
        arms=["blank", "tag"],
        senders=[291, 480],
        trials=trials,
        controls=controls,
        p_intervals=[[str(a), str(b)] for a, b in (x, y)],
        proper_range=None,
        measured_lapse=None,
    )


if __name__ == "__main__":
    print(json.dumps(read(), indent=2, allow_nan=False))
