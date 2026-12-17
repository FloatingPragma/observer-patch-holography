"""Use the single-leaf field solution to forecast remote frequencies on new copies."""

from hashlib import sha256
from pathlib import Path

import numpy as np

from ..echo.forward import matrices
from .reader import infer

HERE = Path(__file__).resolve().parent


def digests(names):
    return {
        name: sha256((HERE / name).resolve().read_bytes()).hexdigest() for name in names
    }


def freeze():
    return digests(
        [
            "PLAN.md",
            "reader.py",
            "source.py",
            "transfer.py",
            "protocol.py",
            "../echo/solve.py",
            "../echo/forward.py",
            "../echo/acquire.py",
        ]
    )


def terminal(reg, h, s, j, fields):
    gates, first, _ = matrices(reg, h, s, j, fields)
    start = min(t for t in first.values() if t)
    stops = [start + k * len(gates) for k in (8, 12)]
    wave = np.eye(len(reg["sites"]))[:, reg["sites"].index(s)]
    erased = wave.copy()
    rows, noise = [], []
    for t in range(1, stops[-1] + 1):
        u = gates[(t - 1) % len(gates)]
        wave = u @ wave
        erased = (abs(u) ** 2) @ erased
        if t in stops:
            rows.append((abs(wave) ** 2).tolist())
            noise.append(erased.tolist())
    return rows, noise


def predict(reg, counts):
    data = {}
    for name, series in counts.items():
        answer = infer(reg, series)
        six = infer(reg, series, 6)["fields"]
        seven = infer(reg, series, 7)["fields"]
        answer["six"] = six
        answer["seven"] = seven
        if len(answer["fields"]) == 1:
            [fields] = answer["fields"]
            direct, erase, opposite = [], [], []
            for h in (0, 1):
                for s, j in [(1112, -4), (1104, 0)]:
                    rows, noise = terminal(reg, h, s, j, fields)
                    other, _ = terminal(reg, h, s, j, [-f for f in fields])
                    direct.extend(rows)
                    erase.extend(noise)
                    opposite.extend(other)
            answer.update(direct=direct, erase=erase, opposite=opposite)
        data[name] = answer
    return data
