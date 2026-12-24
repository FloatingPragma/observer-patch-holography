"""Cross-check trace predictions by a second field replay, and angles by Fourier integration."""

from collections import defaultdict
from math import log, sqrt

import numpy as np
from scipy.special import iv

from model.candidate_laws.unison_loom import connection, reader
from model.candidate_laws.chime import sphere
from model.candidate_laws.unison_weave.continuity import endpoints
from model.candidate_laws.unison_spindle.separated_charge import measure


def traces(info, tape):
    mesh = connection.Mesh(info)
    grid = reader.layout(info)
    limit = min(52, info["passes"])
    slots, side = endpoints(info)
    homes, pos = np.where(side == 1)
    code = sphere._codes(info).reshape(grid.n, -1, 3)[homes, :limit, pos].astype(int)
    gains = np.zeros((limit, len(grid.port)))
    gains[:, slots[homes, pos]] = (code // 3 % 3 - code // 27).T
    u = connection.turns(grid.port, tape["lo"][0] - tape["hi"][0])
    e = np.zeros_like(u)
    means = []
    for g in gains:
        loops, kick = mesh.evaluate(u)
        means.append(connection.channels(loops))
        u, e = mesh.step(u, e, g, kick)
    return np.stack(means), mesh


def phases(x):
    z = x[..., ::2] + 1j * x[..., 1::2]
    angle = np.angle(z)
    return np.sin(3 * angle[..., 0] + 2 * angle[..., 1]), abs(z)


def calculate(data):
    sums = defaultdict(lambda: np.zeros(4))
    for key, info, tape, _, _ in measure.matched(data):
        predicted, mesh = traces(info, tape)
        shuffle = np.arange(mesh.size)
        for corners, _, _ in mesh.rings:
            for i, j in zip(sorted(corners), np.roll(sorted(corners), 1)):
                shuffle[i] = j
        obs, amount = phases(tape["rate"][:52])
        for kind, index in (("native", np.arange(mesh.size)), ("shifted", shuffle)):
            value, mag = phases(predicted[:, index])
            concentrations = amount * mag / 3
            if np.max(concentrations) > 500:
                raise ArithmeticError("use scaled integrals")
            ratios = iv([3, 2], concentrations) / iv(0, concentrations)
            expected = value * ratios.prod(axis=-1)
            for name, rows in (("first", slice(1)), ("later", slice(1, None))):
                w = expected[rows].ravel()
                y = obs[rows].ravel()
                z = 2 * w * y
                sums[name, kind] += np.array(
                    [len(w), w @ y, w @ w, np.sum(np.logaddexp(z, -z) - log(2))]
                )
    return sums


def check(results, second):
    for (name, kind), (n, c, e, cost) in second.items():
        main = results[name]
        ref = main if kind == "native" else main["shifted"]
        np.testing.assert_allclose(
            [n, c, e, 2 * c - cost, -2 * c - cost, sqrt(2 * log(2000) * e)],
            [
                ref[k]
                for k in (
                    "n",
                    "cross",
                    "energy",
                    "log_e",
                    "reverse_log_e",
                    "calibration_limit",
                )
            ],
            atol=1e-7,
            rtol=1e-8,
        )
    if len(second) != 4:
        raise ValueError("incomplete replay")
