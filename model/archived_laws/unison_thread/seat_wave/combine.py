"""Compare coupled forecasts against separately advanced relative links."""

import json
import numpy as np

from ...chime import ports
from ...unison_loom import connection
from ...unison_weave.law import setup
from . import mix, settle


def separate(h, t):
    mesh = connection.Mesh(h)
    _, opening, d, v, c = mix.inputs(h, t)
    port = setup(h)[3]
    z = np.expm1(1j * opening / np.sqrt(12))[:, None, None]
    start = np.eye(5) + z * ports.P[port] + z.conj() * ports.Q[port]
    terms = [(start, np.zeros_like(start)) for _ in range(4)]
    records = []
    for gains in zip(d + v + c, c, d + c, v + c, strict=True):
        terms = [mesh.step(*old, g) for old, g in zip(terms, gains, strict=True)]
        (full, _), (common, _), (both, _), (vacancy, _) = terms
        join = common.conj().transpose(0, 2, 1)
        records.append(
            [
                connection.channels(mesh.loops(link))
                for link in (full, both @ join @ vacancy, vacancy @ join @ both)
            ]
        )
    return np.array(records).transpose(1, 0, 2, 3)


def one(h, t):
    full, ab, ba = separate(h, t)
    other = mix.predictions(*mix.inputs(h, t))["full"]
    if np.max(abs(full - other)) > 1e-9:
        raise ValueError("inconsistent prediction")
    err = float(max(np.max(np.abs(ab[0] - full[0])), np.max(np.abs(ba[0] - full[0]))))
    if err > 1e-10:
        raise ValueError("first kick")
    diff = (ba - ab)[1:]
    delta = (full - ab)[1:]
    unit = diff / np.linalg.norm(diff)
    residue = delta - unit * np.sum(unit * delta)
    y = t["rate"][2:24]

    def score(r, z):
        x = mix.test(r, z)
        x["separated"] = x.get("tail", 1) < 0.01 / 9
        x["unresolved"] = int(np.count_nonzero(np.abs(z) < 1e-10))
        return x

    return dict(
        first=err,
        forward=score(y - ab[1:], delta),
        reverse=score(y - ba[1:], delta - diff),
        both=score(y - ab[1:], residue),
    )


def report():
    return {
        key: one(h, t)
        for key, h, t in settle.verified(settle.JOINT, settle.MIX, settle.mix_pin())
    }


if __name__ == "__main__":
    print(json.dumps(report(), indent=2, allow_nan=False))
