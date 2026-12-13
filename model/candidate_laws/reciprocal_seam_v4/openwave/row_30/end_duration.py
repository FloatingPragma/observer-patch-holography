"""A random stopping comparison between remote launches on the finite wave guide."""

from math import pi, sqrt

import numpy as np

from ...research.free_records.box import cli
from . import end_action as wave

DELAY = 128
DRAWS = 10
G = pi / 4


def weights():
    w = np.ones(1)
    for _ in range(DRAWS):
        w = np.convolve(w, np.ones(DELAY) / DELAY)
    return w


def readout(s, ix, a, b, x):
    """Sharp placement and active odd reports on separate copies at each visit."""
    visits = np.empty((2, 10), complex)
    visits[0] = x
    trials = np.zeros((2, 10))
    signs = np.zeros(9)
    for prob in weights():
        visits[1] = a @ visits[0]
        trials += prob * abs(visits) ** 2
        for j in range(2):
            signs[j::2] += prob * abs(np.diff(visits[j])[j::2]) ** 2 / 2
        visits[0] = b @ visits[1]
    value = np.mean(trials, axis=0) @ np.array(s.electric)[ix] + G * sum(signs)
    return dict(sharp=trials.tolist(), odd=signs.tolist(), mean=float(value))


def pell(n):
    x, y = 0, 1
    for _ in range(n):
        x, y = y, 2 * y + x
    return x


def filtered(s, ix, a, b, x):
    """Keep the success rate of the port comparing a sweep with a hold."""
    u = np.exp(2j * np.mean(s.electric)) * b @ a
    out = (x + 1j * u @ x) / 2
    success = float(np.vdot(out, out).real)
    data = readout(s, ix, a, b, out / sqrt(success))
    z = np.vdot(x, u @ x)
    q = float(2 - 2 * ((1 - 1j) * z).real)
    return dict(
        success=success,
        conditional=data,
        centered_per_attempt=success * (data["mean"] - float(np.mean(s.electric))),
        from_phase=G * q / 4,
    )


def panel(links, f):
    s, ix, _ = wave.waves.short.alternating(links, f, wave.waves.PATH)
    a, b = wave.neutral.layers(s, ix)
    left, right = np.eye(10)[[0, 9]]
    trials = [readout(s, ix, a, b, (left + sign * right) / sqrt(2)) for sign in (1, -1)]
    difference = trials[0]["mean"] - trials[1]["mean"]
    # A mark identifying the launch end destroys every distinction.
    erased = [readout(s, ix, a, b, state)["mean"] for state in (left, right)]
    assert abs(sum(erased) - sum(x["mean"] for x in trials)) < 1e-12
    t = np.exp(2j * (np.mean(s.electric) + G)) * b @ a
    h = (t - t.conj().T) / (2j)
    assert (h @ h)[0, 9] == 0
    ident = np.eye(10)
    rational = G * (ident + 1j * (t - ident) @ np.linalg.inv(t + ident))
    if f is None:
        assert abs(difference + 2 * G / pell(10)) < 1e-10
        assert abs(rational[0, 9] + G / pell(10)) < 1e-14
    return dict(
        f=f,
        plus=trials[0],
        minus=trials[1],
        marked_mean=sum(erased) / 2,
        left_filter=filtered(s, ix, a, b, left),
        inside_filter=filtered(s, ix, a, b, np.eye(10)[3]),
        difference=difference,
        rational_difference=float(2 * rational[0, 9].real),
        wave_difference=0.0,
    )


def read(mounted=False):
    links = wave.waves.wiring(mounted)
    return dict(
        release=wave.waves.step.s.RELEASE,
        manifest_sha256=wave.waves.step.PIN,
        archive_sha256=wave.waves.step.DIGEST,
        level=4,
        seed=wave.waves.step.s.SEED,
        holders=list(wave.waves.PATH),
        counts_per_sweep=2,
        delay_draws=DRAWS,
        delay_choices=DELAY,
        panels=[panel(links, f) for f in (-1, 0, None)],
    )


if __name__ == "__main__":
    cli(read, __file__)
