"""Probe the neutral partner after an impulse on the lower. Keep every failure."""

from hashlib import sha256
import json
from math import pi
from pathlib import Path

import numpy as np

from ...research.free_records.box import cli
from ..row_02.charged_pair import guide, impulse, modes

N = guide.N
STEPS = 60
NEAR = abs(np.subtract.outer(np.arange(N), np.arange(N))) <= 7
BINS = 2


def bound(prob):
    """Phase-blind upper bound on the largest squared product overlap."""
    n = len(prob) // BINS
    bins = prob.reshape(n, BINS, n, BINS).sum(axis=(1, 3))
    return float(np.linalg.norm(np.sqrt(bins), ord=2) ** 2)


def step(v, device, active):
    guide.drift(v, device.price / 2)
    guide.turn(v, active, device.d, device.g)
    guide.drift(v, device.price / 2)


def probe(v, device, active):
    """A pulse on L alone. Ask only if U is at a left end of this matching."""
    a = np.asarray(active)
    b = a + 1
    phase = (1j ** (np.arange(len(v)) % 4))[:, None]
    readings = []
    for setting in (phase, phase.conj()):
        u = v * setting
        step(u, device, active)
        readings.append(float(np.sum(abs(u[:, a]) ** 2)))
    # Check the independent two-order formula, including signed detunings.
    d = device.d[a] / 2
    w = np.hypot(d, device.g)
    s = np.sin(w) / w
    cross = 1j * device.g * s * (np.cos(w) + 1j * d * s)
    x, y = v[a, b], v[b, a]
    assert (
        abs(readings[0] - readings[1] - 4 * np.sum(cross * x * y.conj()).imag) < 2e-12
    )
    return (*readings, float(np.sum(abs(x) ** 2 + abs(y) ** 2)))


def suffixes(device, final, samples):
    """All-pass overlap when monitoring starts late. Evaluate by adjoints."""
    v, z = final.copy(), final.copy()
    answer, marked = [], []
    for t in range(STEPS, -1, -1):
        z[~NEAR] = 0
        answer.append(float(abs(np.vdot(z, v)) ** 2))
        if t in samples:
            # Unread cell mark on L after a yes. Add probabilities over its outcomes.
            by_cell = (z.conj() * samples[t]).reshape(N // BINS, -1).sum(axis=1)
            marked.append(float(np.sum(abs(by_cell) ** 2)))
        if t:
            for u in (v, z):
                guide.drift(u, -device.price / 2)
                guide.turn(
                    u, device.layers[(t - 1) % 5], device.d, device.g, inverse=True
                )
                guide.drift(u, -device.price / 2)
    return answer[::-1], marked[::-1]


def flight(device, packet, pitch, expected):
    cells = (np.arange(N) - guide.X) // 2
    v = device.align(packet * np.exp(1j * pitch * cells[:, None]), inverse=True)
    monitored = v.copy()
    stops, joint_right, samples = [], [], {}
    for t in range(STEPS + 1):
        active = device.layers[t % 5]
        monitored[~NEAR] = 0
        if t in (0, 30):
            samples[t] = monitored.copy()
        p = abs(v) ** 2
        plus, minus, shared = probe(v, device, active)
        passed = float(np.sum(abs(monitored) ** 2))
        stops.append([plus, minus, shared, float(p[NEAR].sum()), bound(p), passed])
        if t % 5 == 0:
            # The earlier charge-current terminal includes a calendar conversion.
            assert abs(impulse.right(device.align(v)) - expected[t // 5]) < 2e-10
            joint_right.append(
                float(np.sum(abs(device.align(monitored)[impulse.CUT :]) ** 2))
            )
        if t < STEPS:
            step(v, device, active)
            step(monitored, device, active)
    odd = float((passed - abs(np.vdot(v, monitored)) ** 2) / 2)
    suffix, marked = suffixes(device, v, samples)
    assert abs(suffix[0] - passed + 2 * odd) < 1e-11
    for _ in range((600 - STEPS) // 5):
        device.advance(v)
    return dict(
        pitch=pitch,
        stops=np.round(stops, 13).tolist(),
        joint_right=np.round(joint_right, 13).tolist(),
        cell_mark_at_0_or_30=np.round(marked, 13).tolist(),
        suffix=np.round(suffix, 13).tolist(),
        passed_odd=round(odd, 13),
        free_close_at_600=round(float(np.sum(abs(v[NEAR]) ** 2)), 13),
    )


def read(mounted=False):
    chart, _ = guide.wiring(mounted)
    data = Path(impulse.__file__).with_suffix(".json").read_bytes()
    original = json.loads(data)
    identity = ("level", "seed", "release", "archive_sha256", "manifest_sha256")
    assert all(chart[k] == original[k] for k in identity)
    assert original["cut"] == chart["holders"][impulse.CUT]
    assert original["counts_per_sweep"] == len(chart["layers"]) == 5
    trials = []
    for f, panel in zip((-1, 0), original["panels"], strict=True):
        assert panel["field"] == f
        device = guide.Guide(chart["layers"], f)
        for name, mode in zip(
            ("first", "second"), modes.candidates(f, pi), strict=True
        ):
            packet = impulse.spread(mode)
            for sign, expected in zip((1, -1), panel[name]["right"], strict=True):
                trial = flight(device, packet, sign * original["kick"], expected)
                trials.append(dict(field=f, profile=name, **trial))
    return dict(
        **{k: chart[k] for k in identity},
        impulse_sha256=sha256(data).hexdigest(),
        columns=["plus", "minus", "shared", "free_close", "product_upper", "passed"],
        trials=trials,
    )


if __name__ == "__main__":
    cli(read, __file__)
