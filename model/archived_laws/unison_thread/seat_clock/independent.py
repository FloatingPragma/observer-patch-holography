"""Independent direct matrix propagation along the high endpoints' transfers."""

import numpy as np

from ...chime import ports, sphere
from ...unison_loom import connection
from ...unison_weave.law import PLUS, TEST, setup
from ..passage.audit import _tick, _paths


def probabilities(h, tape, rows, points):
    mesh = connection.Mesh(h)
    axes = setup(h)[-1]
    code = sphere._codes(h).reshape(len(h["faces"]), -1, 3)
    last = max(r["t"] for r in rows)
    tick = np.array([[_tick(r), _tick(s)] for s, r in points]).transpose(1, 0, 2, 3)
    hands = np.tile(PLUS, (len(rows), len(points), 1))
    sites = [r["origin"] for r in rows]
    results = np.full((len(rows), len(points)), np.nan)
    for t in range(1, last + 1):
        calls, _, g = _paths(mesh.ends, tape["lab"][t - 1], code[:, t - 1].astype(int))
        z = (np.sqrt(connection.S) * (tape["lo"][t - 1] - tape["hi"][t - 1]) / 2)[
            :, None, None
        ]
        c = np.expm1(1j * z)
        turn = np.eye(5) + c * ports.P[axes] + c.conj() * ports.Q[axes]
        if t == 1:
            link = turn
            e = np.zeros_like(link)
        for i, r in enumerate(rows):
            if t > r["t"]:
                continue
            path, sites[i], alive = calls[sites[i]]
            moving = any(single and swap for _, _, _, single, swap in path)
            if alive != (t < r["t"]) or moving != (t in r["moving"]):
                raise ValueError("different movement or release")
            u = (tick[int(moving)] @ hands[i, :, :, None])[..., 0]
            for edge, a, b, _, swap in path:
                u = u @ (turn[edge].T if a < b else turn[edge].conj())
                if swap:
                    u = u @ (link[edge].T if a < b else link[edge].conj())
            hands[i] = u
            if not alive:
                if sites[i] != r["j"]:
                    raise ValueError("different release detector")
                results[i] = abs(u @ TEST[sites[i] % 2].conj()) ** 2
        if t < last:
            link, e = mesh.step(link, e, g)
    if not np.isfinite(results).all():
        raise ValueError("missing prediction")
    return results
