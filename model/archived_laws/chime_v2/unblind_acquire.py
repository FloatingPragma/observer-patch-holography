"""Produce a sealed package of unprojected pointer reports, without model forecasts."""

import json
from pathlib import Path
import numpy as np
from ..chime import memory, sphere, ticks, delivery
from . import meters

ROOT = Path(__file__).parent
OUT = ROOT / "witness"
SEED = 605186
SCALE = 512


def encode(v):
    a = np.rint(np.asarray(v) * SCALE)
    if np.max(abs(a)) >= 32767:
        raise ArithmeticError("range exceeded")
    return a.astype("<i2")


def batch(log, rng, n, lag, mute):
    edges, area, *_ = memory.chart(log)
    B = np.zeros((len(edges), len(area)))
    B[np.arange(len(edges)), edges[:, 0]] = 1
    B[np.arange(len(edges)), edges[:, 1]] = -1
    B /= np.sqrt(area)
    s, m = memory.settings(0)
    h = memory.H

    def noise(size=len(area)):
        return rng.standard_normal((n, size))

    x, p = np.sqrt(1.5) * noise(), np.sqrt(1.5) * noise() + memory.impulse(log)
    diff = []
    rate = []
    for i in range(m):
        for j in range(2):
            d = x @ B.T
            diff.append(d + noise(len(edges)) / np.sqrt(s))
            p += (-h * d / 2 + noise(len(edges)) * np.sqrt(s / 4)) @ B
            if j == 0:
                rate.append(p + noise() / np.sqrt(2 * s))
                x += h * p + np.sqrt(s / 2) * noise()
    early = x + noise() / np.sqrt(2)
    signs = rng.choice([-1.0, 1.0], size=x.shape)
    p += signs + noise() / np.sqrt(2)
    if not mute:
        for i in range(lag):
            p -= h / 2 * (x @ B.T) @ B
            x += h * p
            p -= h / 2 * (x @ B.T) @ B
    return dict(
        edge=encode(np.stack(diff, axis=1).reshape(n, m, 2, -1)),
        rate=encode(np.stack(rate, axis=1)),
        early=encode(early),
        kick=signs.astype("i1"),
        late=encode(x),
    )


def audit_source(log):
    # Exact one-trial parity against the original, scalar acquisition.
    raw, stamps = meters.acquire(log, SEED)
    packet = batch(log, np.random.default_rng(SEED), 1, 1, False)
    for key, value in packet.items():
        np.testing.assert_array_equal(
            value[0], raw[key] if key == "kick" else encode(raw[key])
        )
    for i in (0, 19):
        delivery.audit(log, raw, i)


def generate():
    OUT.mkdir(exist_ok=True)
    log = sphere.settle(0, 1801)
    if log != json.loads((ROOT / "records/0/home.json").read_text()):
        raise ValueError
    audit_source(log)
    # Public data about the settlement, without random generator keys or controls.
    public = {
        key: log[key]
        for key in [
            "faces",
            "neighbors",
            "records",
            "records_sha256",
            "partners",
            "initial_loads",
            "ballots",
            "stop_flags",
            "passes",
        ]
    }
    (OUT / "homes.json").write_text(json.dumps(public, separators=(",", ":")) + "\n")
    rng = np.random.default_rng(SEED + 1)
    for lag, mute in [(1, False), (2, False), (3, False), (3, True)]:
        stamps = ticks.Receipts(log)
        for _ in range(4):
            stamps.close()
        stamps.first()
        for _ in range(lag):
            stamps.close()
        records = [batch(log, rng, 512, lag, mute) for _ in range(8 if mute else 32)]
        package = {k: np.concatenate([p[k] for p in records]) for k in records[0]}
        name = "off" if mute else str(lag)
        np.savez_compressed(
            OUT / (name + ".npz"),
            **package,
            **{"stamp_" + key: v for key, v in stamps.packet().items()},
            scale=SCALE,
            home_sha=log["records_sha256"],
        )
        print(name, package["late"].shape, flush=True)


if __name__ == "__main__":
    generate()
