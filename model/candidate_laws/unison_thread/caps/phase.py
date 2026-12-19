"""Direct response to changing one cap, from delivered settings alone."""

import json
import numpy as np

from ...chime import ports, sphere
from ...unison_loom.connection import Mesh
from ...unison_spindle.law import STEP
from ...unison_weave.law import PLUS, TEST, setup
from .. import law
from ..passage.phase_check import _contacts
from . import read, prepare

SEED = 1581103
LABEL = 7
SITE = 11


def forecast(info, tape):
    if "seed" in info:
        raise ValueError("only delivered settings")
    n = len(info["faces"])
    mesh = Mesh(info)
    axes = setup(info)[-1]
    hands = np.tile(PLUS[None, None, :, None], (1, n, 1, 1))
    words = sphere._codes(info).reshape(n, -1, 3)
    for t in range(LABEL):
        theta = (tape["lo"][t] - tape["hi"][t]) / np.sqrt(12)
        c = np.expm1(1j * theta[:, None, None])
        pulse = np.eye(5) + c * ports.P[axes] + c.conj() * ports.Q[axes]
        if t == 0:
            u = pulse.copy()
            e = np.zeros_like(u)
        codes = words[:, t].astype(int)
        hands = STEP @ hands
        current, _ = _contacts(mesh.ends, tape["lab"][t], codes, pulse, u[None], hands)
        ask = law.trigger(codes)
        if t + 1 == LABEL:
            if not ask[SITE]:
                raise ValueError("no read")
            return hands[0, SITE, :, 0]
        hands[:, ask, :, 0] = PLUS
        u, e = mesh.step(u, e, current)


def chance(word):
    return float(abs(TEST[SITE % 2].conj() @ word) ** 2)


def view(name, root=read.ROOT):
    key = f"{SEED}-{name}"
    m = json.loads((root / "manifest.json").read_bytes())["cases"]
    return read.decode(*read.verify(root / key, m[key]))


def compare(base, other):
    from .. import window

    frames = []
    for r in (base, other):
        head, first = window.through(r.head, r.readings, LABEL)
        frames.append(forecast(head, first))
    t = LABEL - 1
    np.testing.assert_array_equal(
        base.readings["lab"][:LABEL], other.readings["lab"][:LABEL]
    )
    np.testing.assert_array_equal(base.codes[1:LABEL], other.codes[1:LABEL])
    np.testing.assert_allclose(
        (base.readings["lo"] - base.readings["hi"])[:LABEL],
        (other.readings["lo"] - other.readings["hi"])[:LABEL],
        atol=1e-12,
        rtol=0,
    )
    for r in (base, other):
        if (
            r.flow[t, 68] != -1
            or r.codes[t, SITE, 1] // 27 != 0
            or r.codes[t, SITE, 1] // 9 % 3 != 1
        ):
            raise ValueError(("wrong swap", r.codes[t, SITE]))
    diff = other.flow[0] - base.flow[0]
    if np.any(base.flow[1:t, diff != 0]):
        raise ValueError("prior crossing")
    # The hand arrives via 10 -> 11. Later contacts at 11 must not swap it again.
    check = base.codes[t, SITE, 2]
    if (check // 27 + check // 9 % 3) % 2 == 1 and check // 27 != check // 3 % 3:
        raise ValueError("later swap")
    angle = t * int(diff[68])
    moved = frames[0] * np.exp(1j * angle * np.array([1 / 9] * 3 + [-1 / 6] * 2))
    err = float(np.max(abs(moved - frames[1])))
    if err > read.PAD:
        raise ValueError("phase error", err)
    return dict(
        factor=angle,
        phase=angle * 5 / 18,
        positive=list(map(chance, frames)),
        shifted=chance(moved),
        error=err,
        slots=base.codes[t, SITE].tolist(),
        partners=base.readings["lab"][t, SITE].tolist(),
    )


def report():
    a, b = view("pp"), view("pm")
    return dict(
        **compare(a, b), signs=[int(u.answers[LABEL - 1, SITE]) for u in (a, b)]
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=1))
