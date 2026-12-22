"""Retrospective clock limits and one illustrative neighbouring-contact schedule."""

import json
from math import asin, cos, pi, sqrt
import numpy as np

from ..chime import ports
from ..unison_reply import front, packet
from . import acquire as A, forecast as F, law, chart

EDGE = 1 / 93


def stages(visits):
    """Earliest mutual availability after both partners know their lists."""
    done = np.zeros(20, int)
    for i, j in front._contacts(visits):
        done[i] = done[j] = 1 + max(done[i], done[j])
    return int(max(done))


def pair(mesh, entry, angle, age):
    # Transport the elapsed clock basis, keeping the calibrated kicks fixed.
    axis = np.outer(ports.N[1], ports.N[1])
    z = np.zeros((5, 2), complex)
    z[:3, 0] = (axis + np.exp(-1j * pi * age / 6) * (np.eye(3) - axis))[:, 0]
    z[3, 1] = np.exp(-1j * pi * age / 6 * (3 + sqrt(5)) / 2)
    # Independent propagation on the recorded contact words.
    out = []
    for a, b, neighbours in [(4, 3, [2, 8]), (3, 4, [7, 0])]:
        sign = 1 if a < b else -1
        v = ports.pulse(int(mesh.port[3]), sign * (angle + entry[3])) @ z
        for neighbour in neighbours:
            (e,) = np.flatnonzero((mesh.pair == sorted((b, neighbour))).all(axis=1))
            s = 1 if b < neighbour else -1
            v = ports.pulse(int(mesh.port[e]), s * entry[e]) @ v
        out.append(v)
    return out


def report():
    rows = [record for arm, _, record in A.load("fit") if arm[-1] is None]
    info, t, _ = rows[0]
    meter, entry, mesh = F.response(info, t)
    n = chart.frame(chart.parents(info))
    length = np.linalg.norm(n[:, None] - n[None, :], axis=-1)
    dist = length[np.arange(20)[:, None], np.asarray(info["neighbors"])]
    np.testing.assert_allclose(dist, dist[0, 0], rtol=0, atol=1e-11)
    radius = float(EDGE / dist[0, 0])
    depths = [stages(order) for _, u, _ in rows for order in u["lab"]]
    np.testing.assert_allclose(
        pair(mesh, entry, meter["turn"], 1),
        F.bases(mesh, entry, meter["turn"]),
        rtol=0,
        atol=1e-11,
    )
    observed = json.loads((A.HERE / "score.json").read_text())["arms"][law.LAW][
        "settings"
    ]
    w = float(ports.N[1, 0] ** 2)
    factor = 2 * w * (1 - w) * cos(pi / 16) ** 2
    lower = observed["00"]["bands"]["left"][0]
    loss = 12 / pi * asin(sqrt((0.5 - lower) / factor))
    trials = []
    for speed in (0.5, 0.75, 0.9, 0.99):
        deficit = EDGE / speed * (1 - sqrt(1 - speed**2))
        bases = pair(mesh, entry, meter["turn"], 1 - deficit)
        misses = {}
        for key, row in observed.items():
            p = F.probabilities(bases, A.banks(), int(key[0]), int(key[1]), False)
            if key[0] == "0":
                np.testing.assert_allclose(
                    p["left"],
                    0.5 - factor * np.sin(pi * deficit / 12) ** 2,
                    rtol=0,
                    atol=1e-11,
                )
            for name, (lo, hi) in row["bands"].items():
                misses[key + name] = float(max(0, lo - p[name], p[name] - hi))
        trials.append(
            dict(
                speed=speed,
                loss=deficit,
                misses=sum(x > 1e-9 for x in misses.values()),
                largest=max(misses.values()),
            )
        )
    return dict(
        receipt=packet.digest(A.paths("fit")[0]),
        thresholds=packet.digest(A.HERE / "score.json"),
        free_loss_bound=loss,
        straight_chord_bound=sqrt(1 - (1 - loss) ** 2),
        stages=len(depths),
        max_depth=max(depths),
        radius=radius,
        schedule_upper=(1 + max(depths)) * 3 * EDGE,
        trials=trials,
    )


if __name__ == "__main__":
    path = A.HERE / "duration.json"
    path.write_text(json.dumps(report(), indent=2, allow_nan=False) + "\n")
