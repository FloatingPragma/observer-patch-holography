"""Predict both incoming triplet thresholds before the new settlements."""

from math import pi
from pathlib import Path
import json
import numpy as np
from ....chime import ports
from ....unison_loom import reader
from ....unison_reply import packet
from ..refinement import read
from ..windows import held

HERE = Path(__file__).parent
FILE = HERE / "forecast.json"
SITES = (24, 62)
SEED = 202612922
TURNS = ((5, 5, 0, 1), (5, 5, 1, 0))
RAYS = (
    ((66235665, 4607239), (-35950563, 32749246), (19698984, 53278550)),
    ((64286407, 54439755), (25273047, 40084668), (18673644, 17588587)),
)
PLACEMENTS = (
    (0, 0, 0, 0, 0),
    (0, 0, 0, 0, 0.001),
    (1 / 31, 0, 0, 0, 0),
    (0, 0, 0, 1 / 31, 0),
)
SLOPE = 0.07


def angles():
    info, t, _ = next(value for key, value in held.load() if key[0] == SEED)
    m = reader.layout(info)
    visits = t["lab"][0]
    words = read.words(info)[0]
    np.testing.assert_array_equal(words[list(SITES)], [[22, 40, 40], [58, 40, 40]])
    np.testing.assert_array_equal(visits[list(SITES)], [[62, 2, 27], [24, 63, 21]])
    u = (t["lo"][0] + t["hi"][0]) / 2
    d = (t["lo"][0] - t["hi"][0]) / 2
    incoming = d * np.sqrt((1 + 1 / (u**2 + d**2)) / 3)
    index = {tuple(pair): k for k, pair in enumerate(m.pair)}
    result = []
    for i, v in enumerate(SITES):
        x = visits[v, 0]
        pairs = [(x, v), (x, v), *((v, y) for y in visits[v, 1:])]
        edges = [index[tuple(sorted(pair))] for pair in pairs]
        np.testing.assert_array_equal(m.port[edges], TURNS[i])
        turns = incoming[edges]
        turns[0] = d[edges[0]] / np.sqrt(3)  # |gain|=1
        result.append(
            [float(q if a < b else -q) for q, (a, b) in zip(turns, pairs, strict=True)]
        )
    return result


def triplet(site, turns, placement):
    if min(placement) < 0 or sum(placement) > 1:
        raise ValueError("clock simplex")
    axis = np.outer(ports.N[1], ports.N[1])

    def free(t):
        return axis + np.exp(-1j * pi * t / 6) * (np.eye(3) - axis)

    result = free(1 - sum(placement))
    for port, angle, b in zip(TURNS[site], turns, placement[:4], strict=True):
        result = free(b) @ ports.pulse(port, angle)[:3, :3] @ result
    return result


def forecast():
    settings = np.zeros((4, 2, 5), complex)
    thresholds = np.empty((4, 2))
    for i, turns in enumerate(angles()):
        v = np.array([complex(x, y) for x, y in RAYS[i]])
        v /= np.linalg.norm(v)
        base = triplet(i, turns, PLACEMENTS[0])
        for k, placement in enumerate(PLACEMENTS):
            moved = triplet(i, turns, placement)
            settings[k, i, :3] = base @ moved.conj().T @ v if k else v
            thresholds[k, i] = abs(np.vdot(v, moved[:, 0])) ** 2 / 2
    return settings, thresholds


def settings():
    return forecast()[0]


def report():
    from . import certify

    return dict(
        calibration=packet.digest(held.paths("held")[0]),
        plan=packet.digest(HERE / "PLAN.md"),
        files={
            name: packet.digest(HERE / name) for name in ("predict.py", "certify.py")
        },
        receivers=SITES,
        turns=TURNS,
        angles=angles(),
        placements=PLACEMENTS,
        thresholds=forecast()[1].tolist(),
        certificates=certify.check(),
    )


if __name__ == "__main__":
    data = report()
    encoded = json.dumps(data, allow_nan=False, indent=2) + "\n"
    if FILE.exists() and json.loads(FILE.read_bytes()) != json.loads(encoded):
        raise ValueError("forecast changed")
    if not FILE.exists():
        FILE.write_text(encoded)
    print(data["thresholds"], data["certificates"])
