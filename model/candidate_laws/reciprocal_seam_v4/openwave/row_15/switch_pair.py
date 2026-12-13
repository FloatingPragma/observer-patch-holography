"""Compare switch work and visit cost from two local preparations."""

from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from . import local_join as j
from ..row_13.joint_rates import replay

UNIT = 10**9


def predict(x, y, sign):
    g = np.pi / 4
    w = np.hypot(g, 1 / 24)
    one = x + y - 2 * x * y * (1 + sign)
    odd = 0.25 - (x + y) / 8 + 3 * one / 8
    transfer = one * (g * np.sin(w) / w) ** 2
    return np.array([one, odd, transfer, 2 * g * odd, transfer / 12])


def pairs(a, b):
    u, v = np.kron(a, b), np.kron(b, a)
    for sign in (1, -1, 0, np.exp(1j * np.pi / 3)):
        # A matrix of columns denotes a mixture with those squared norms.
        yield (
            round(2 * sign.real),
            ((u + sign * v)[:, None] if sign else np.stack((u, v), axis=1))
            / np.sqrt(2),
        )


def observe(s, live):
    def odd(k):
        return np.linalg.norm(live - live[s.swaps[k]]) ** 2 / 4

    weight = np.sum(abs(live) ** 2, axis=1)
    fields = weight @ (np.asarray(s.fluxes) ** 2 / 9)
    signs = [odd(k) for k in s.layers[0]]
    active = sum(fields) / 12 + np.pi / 2 * sum(signs)
    assert abs(weight.sum() - 1) < 1e-12
    return np.rint(UNIT * np.array([*fields, *signs, active])).astype(int).tolist()


def read(mounted=False):
    raw = Path(j.__file__).with_suffix(".json").read_bytes()
    ref = json.loads(raw)
    route = j.f.e.m.route(12, mounted)
    assert ref["manifest"] == j.f.e.m.source(mounted)[0]["manifest_sha256"]
    assert route["holders"][:6] == ref["holders"]
    assert route["priorities"][:5] == ref["priorities"]
    s, side, v, _ = j.setup()
    _, theta, steps, wait, cols = j.controls(s, side, v)
    inner = np.array(side.words)[:, 1] == 5
    pair = np.array(s.words)[:, 2:4] == 5
    moved = np.array(s.fluxes)[:, -1] != 0
    rates = np.rint(UNIT * np.sum(abs(cols[inner][:, [1, 3, 5]]) ** 2, axis=0)).astype(
        int
    )
    shots = []
    for i, k in [(1, 3), (1, 5)]:
        for code, x in pairs(cols[:, i], cols[:, k]):
            if code == 1 and k == 3:
                continue
            start = v @ x
            before = steps[1] @ (steps[0] @ start)
            control = wait @ before
            assert (
                np.linalg.norm(control - np.exp(-1j * (theta[i] + theta[k])) * start)
                < 1e-12
            )
            after = steps[2] @ before
            shots.append(
                dict(
                    lines=[i, k],
                    twice_cosine=code,
                    launch=observe(s, start),
                    isolated=observe(s, control),
                    joined=observe(s, after),
                    one=round(UNIT * np.linalg.norm(before[pair.sum(1) == 1]) ** 2),
                    odd=round(
                        UNIT * np.linalg.norm(before - before[s.swaps[4]]) ** 2 / 4
                    ),
                    transfer=round(UNIT * np.linalg.norm(after[moved]) ** 2),
                )
            )
    return dict(
        holders=ref["holders"],
        priorities=ref["priorities"],
        manifest=ref["manifest"],
        source_sha256=sha256(raw).hexdigest(),
        unit=UNIT,
        inner=rates.tolist(),
        shots=shots,
    )


verify = replay("inner", "shots")

if __name__ == "__main__":
    j.f.e.cli(read, __file__, verify=verify)
