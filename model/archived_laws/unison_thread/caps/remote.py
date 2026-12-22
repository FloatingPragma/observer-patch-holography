"""Conditional home-0 clock forecasts from the actual held comparisons, without signs."""

import json
import numpy as np

from ...chime import ports, sphere
from ...unison_loom import connection
from ...unison_spindle.law import STEP, RATIO
from ...unison_weave.law import PLUS, setup
from .. import law
from ..passage.phase_check import _contacts
from . import prepare, read

OMEGA = np.pi / 6
FREQUENCY = 20 * OMEGA * RATIO
ARMS = ("pp", "pm")
HERE = prepare.HERE


def amplitude(c, z, r, angle=None):
    r = np.atleast_1d(r)
    phase = -FREQUENCY * r if angle is None else np.asarray(angle)
    a = c @ np.exp(-1j * OMEGA * np.arange(21)[:, None] * r)
    return a + z[:, None] * np.exp(1j * phase)


def polynomial(head, tape):
    if "seed" in head:
        raise ValueError("hidden setting")
    mesh = connection.Mesh(head)
    axes = setup(head)[-1]
    lookup = {tuple(k): i for i, k in enumerate(mesh.ends)}
    words = sphere._codes(head).reshape(80, -1, 3).transpose(1, 0, 2).astype(int)
    if np.any(words[:20, 3] // 3 % 3 != 1) or np.any(words[:20, 0] != 70):
        raise ValueError("unheld")
    theta = (tape["lo"][:21] - tape["hi"][:21]) / np.sqrt(12)
    axis = np.outer(ports.N[1], ports.N[1])
    coeff = np.zeros((5, 21), complex)
    coeff[:, 0] = STEP @ PLUS
    hand = np.tile(PLUS[None, None, :, None], (1, 80, 1, 1))
    for t in range(21):
        d = np.expm1(1j * theta[t, :, None, None])
        pulse = np.eye(5) + d * ports.P[axes] + d.conj() * ports.Q[axes]
        if t == 0:
            u = pulse.copy()
            e = np.zeros_like(u)
        else:
            a = coeff[:3]
            if max(abs(a[:, -1])) > 1e-10:
                raise ArithmeticError("degree overflow")
            a[:] = axis @ a + (np.eye(3) - axis) @ np.roll(a, 1, axis=1)
        neighbors = tape["lab"][t]
        steps = []
        for k, j in enumerate(neighbors[3]):
            steps.append((3, j))
            if j == 0 and t == 20:
                if words[t, 3, k] != 52 or not np.all(
                    words[t, 3, :k] == np.where(neighbors[3, :k] == 1, 30, 40)
                ):
                    raise ValueError("earlier source")
                idx = int(np.flatnonzero(neighbors[0] == 3)[0])
                if words[t, 0, idx] != 68 or np.any(words[t, 0, idx + 1 :] != 40):
                    raise ValueError("missing final single")
                steps.extend((0, h) for h in neighbors[0, idx + 1 :])
                break
        for i, j in steps:
            edge = lookup[min(i, j), max(i, j)]
            gate = pulse[edge]
            coeff = (gate if i < j else gate.conj().T) @ coeff
            if t == 20 and (i, j) == (3, 0):
                coeff = u[edge].conj().T @ coeff
        hand = STEP @ hand
        current, _ = _contacts(mesh.ends, neighbors, words[t], pulse, u[None], hand)
        ask = law.trigger(words[t])
        if t < 20:
            hand[:, ask, :, 0] = PLUS
            u, e = mesh.step(u, e, current)
    if not ask[0]:
        raise ValueError("no active sign")
    p = float(abs(PLUS.conj() @ hand[0, 0, :, 0]) ** 2)
    c, z = coeff[0] / np.sqrt(2), coeff[3, 0] / np.sqrt(2)
    test = abs(amplitude(c[None, :], np.array([z]), 1)[0, 0]) ** 2
    if abs(test - p) > 1e-9 or np.max(abs(coeff[3:, 1:])) > 1e-10:
        raise ArithmeticError("clock mismatch")
    return c, z, p


def model(groups):
    c = np.array([r["real"] for r in groups]) + 1j * np.array(
        [r["imag"] for r in groups]
    )
    return c[:, :21], c[:, 21]


def report():
    m = json.loads((read.ROOT / "manifest.json").read_bytes())
    groups = {}
    for arm in ARMS:
        rows = []
        for seed in prepare.HELD:
            key = f"{seed}-{arm}"
            info, tape, _ = read.verify(read.ROOT / key, m["cases"][key])
            c, z, p = polynomial(info, {k: tape[k] for k in ("lo", "hi", "lab")})
            vec = np.r_[c, z]
            rows.append(
                dict(key=key, real=vec.real.tolist(), imag=vec.imag.tolist(), p=p)
            )
        groups[arm] = rows
    a, b = (model(groups[k]) for k in ARMS)
    err = float(max(abs(x - y).max() for x, y in zip(a, b, strict=True)))
    if err > 1e-9:
        raise ValueError("different clock settings", err)
    return dict(
        plan=prepare.digest(HERE / "REMOTE_PLAN.md"),
        settings=prepare.digest(read.ROOT / "manifest.json"),
        difference=err,
        groups=groups,
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=1, allow_nan=False))
