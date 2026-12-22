"""Predictions from a controlled prefix and a proposed set of opening contrasts."""

import json
from pathlib import Path

import numpy as np

from ...unison_spindle import law as spindle
from .. import front, prefix, turn
from ..front import field, ports

HERE = Path(__file__).parent
N = 96
SEED = 1990003
ROWS = {
    "signal0": (0, -1, 2, 1, -1 / 4),
    "signalPi": (1, -1, 2, 1, -1 / 4),
    "quiet0": (0, -2, 2, 1, -1 / 4),
    "quietPi": (1, -2, 2, 1, -1 / 4),
    "clock": (0, -2, 2, 15 / 8, -15 / 8),
}
EDGES = [10, 14, 11, 15]
LINK = 9


def inputs(info, tape):
    """The crossing offer is fixed by the old preparation. Take no active signs."""
    mesh = field.layout(info)
    if mesh.pair[EDGES + [LINK]].tolist() != [
        [11, 16], [10, 11], [12, 17], [12, 13], [11, 12]
    ]:
        raise ValueError("different wiring")
    gains = front._gains(mesh, front._words(info)[:2], tape["lab"][:2])
    z = (tape["lo"][0] - tape["hi"][0]) / np.sqrt(12)
    links = field.pulses(ports.H[mesh.port], z)
    electric = np.zeros_like(links)
    for gain in gains:
        _, force = field.loops_and_gradient(mesh, links)
        electric += gain[:, None, None] * field.Y - field.H * force
        links = links @ field.drift(electric)
    cross = (tape["lo"][2, LINK] - tape["hi"][2, LINK]) / np.sqrt(12)
    return mesh.port, links[LINK], cross


def row_vector(calibration, angles, before):
    port, link, cross = calibration
    a, b, c, d = np.pi * np.array(angles)

    def pulse(e, x):
        return field.pulses(ports.H[port[[e]]], np.array([x]))[0]

    # The home with the higher address receives the adjoint of its pulse.
    read = field.RESET.conj() @ pulse(15, d) @ pulse(11, c)
    row = read @ link @ pulse(9, cross)
    return row @ pulse(14, -b) @ pulse(10, a) if before else row


def compare(row):
    """Project the calibrated transition amplitude onto the three eigenspaces."""
    eig = spindle.FREQUENCIES
    ratio = (3 + np.sqrt(5)) / 2
    np.testing.assert_allclose(eig, [0, 1, 1, ratio, ratio], atol=1e-12, rtol=0)
    parts = (row @ spindle.BASIS) * (spindle.BASIS.conj().T @ field.RESET)
    amps = np.array([parts[0], parts[1:3].sum(), parts[3:].sum()])
    w = np.exp(-1j * np.pi / 6)
    free = np.exp(-1j * np.pi / 6 * np.array([0, 1, ratio]))
    unit = amps * free
    return {
        "native": float(abs(unit.sum()) ** 2),
        "stop": float(abs(amps.sum()) ** 2),
        "double": float(abs(amps @ (free**2)) ** 2),
        "loom": float(abs(amps[0] + amps[1] + w * amps[2]) ** 2),
        "dephase": float(abs(unit[0] + unit[1]) ** 2 + abs(unit[2]) ** 2),
        "radii": np.abs(amps).tolist(),
        "ceiling": float(np.abs(amps).sum() ** 2),
    }


def forecast():
    info, tape, _ = prefix.load()["zero"]
    earlier = turn.prediction(info, tape)["plus"]
    calib = inputs(info, tape)
    out = {}
    for name, (phase, *angles) in ROWS.items():
        first = earlier["pi" if phase else "zero"]
        plus, minus = [compare(row_vector(calib, angles, b)) for b in (True, False)]
        out[name] = dict(
            gate=first,
            plus=plus,
            minus=minus,
            local=first * plus["native"] + (1 - first) * minus["native"],
        )
    if not out["signal0"]["minus"]["ceiling"] < 0.495:
        raise ValueError("wrong time-only bound")
    return out


if __name__ == "__main__":
    print(json.dumps(forecast(), allow_nan=False, indent=1))
