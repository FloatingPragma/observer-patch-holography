"""Weigh a signal on a previously used instrument, calibrated by that home."""

from collections import Counter
import json
from pathlib import Path
import sys
import numpy as np
from ..unison_tally.meters import require
from ..unison_return_field.replay import delivered
from ..unison_aperture.inverse import Band, obs
from ..unison_aperture.stop.read import agree
from .ledger import rows_at
from .law import LAWS, settings
from .pressure import estimate
from .weigh import paired, scalar


def moving(solution, P, W, i, j, p, y):
    # The current powers and both clocks stay hidden. Compute only
    # the change in pressure squared using the earlier calibration.
    R, x, z, t = solution
    G = [[1, x, t], [x, 1, z], [t, z, 1]]
    a = sum(P[k] * G[k][i] for k in range(3))
    b = sum(P[k] * G[k][j] for k in range(3))
    delta = p * p + y * y + 2 * (p * y * G[i][j] + p * a + y * b)
    E = R + W
    after = E * E + delta
    if E.l <= 0 or after.l <= 0:
        return
    work = delta / (after.root() + E)
    if work.admits(0):
        return
    V = ((p - y) * (p + y) / work - work) / 2
    m2 = (V - y) * (V + y)
    if V.l <= 0 or m2.l <= 0:
        return
    m = m2.root()
    if m.width() > 0.02:
        return
    return m, scalar(p, y, R, G[i][j]), V + work, V


def compare(panel, home, c, examples):
    calibration = {}
    estimate(panel, Counter(), home, [], "release", calibration)
    if not calibration:
        return
    mark, solution = calibration[home]
    P = [Band(0) for _ in range(3)]
    W = Band(0)
    for n, row in enumerate(panel):
        h = row[3:6]
        r = row[102:-2].reshape(3, 12)
        for k, d in enumerate(r):
            P[k] -= obs(d[7] / 1e6)
            W += obs(d[8] / 1e6)
        if row[0] > mark and h.sum() == 1e6:
            c["offer"] += 1
            if r[:, 4].sum() != 1e6:
                return
            c["exit"] += 1
            i, j = int(h.argmax()), int(r[:, 4].argmax())
            p = obs(r[i, 0] / 1e6)
            y = obs(r[j, 2] / 1e6)
            inferred = moving(solution, P, W, i, j, p, y)
            if inferred is None:
                return
            mass, reset, U, V = inferred
            c["weighed"] += 1
            require(
                agree(U, obs(r[i, 1] / 1e6)) and agree(V, obs(r[j, 3] / 1e6)),
                "power check",
            )
            clocks = paired(panel, n, i, j)
            if clocks is None:
                return
            q, phi, theta, local, m = clocks
            require(agree(phi, mass * local / 2), "optical clock")
            if m is None:
                return
            require(agree(mass, m), "in flight")
            c["timed"] += 1
            if reset is not None:
                c["reset"] += 1
                c["reset_agrees"] += int(agree(reset, m))
            examples.append(
                dict(
                    home=home,
                    mark=int(row[0]),
                    q=q,
                    incoming=p.mid(),
                    outgoing=y.mid(),
                    mass=mass.values(),
                    first=phi.values(),
                    second=theta.values(),
                    guide=local.values(),
                    ratio=m.values(),
                    reset=reset.values() if reset else None,
                )
            )
            return
        if r[:, 5].sum() != 0:
            return
        require(not r[:, 9].any(), "no earlier emission")
        for k, d in enumerate(r):
            if h[k]:
                P[k] += obs(d[0] / 1e6)
                W += obs(d[1] / 1e6)
            if d[4]:
                P[k] += obs(d[2] / 1e6)
                W -= obs(d[3] / 1e6)


def read(info, tape, name, arm):
    counts = Counter()
    examples = []
    for i in range(len(info["neighbors"])):
        rows = rows_at(tape["lab"][:, i], "release")
        compare(rows[1:], i, counts, examples)
    return dict(counts=dict(counts), examples=examples), {}


if __name__ == "__main__":
    root = Path(sys.argv[1])
    for panel in sys.argv[2:] or ("pilot", "test"):
        data = {}
        for name, key, spec, a, b in delivered(
            root / panel, LAWS["release"], settings(panel), read
        ):
            data[name + key] = a
            print(name, key, a["counts"], flush=True)
        (root / panel / "moving.json").write_text(
            json.dumps(data, indent=2, allow_nan=False) + "\n", encoding="utf-8"
        )
