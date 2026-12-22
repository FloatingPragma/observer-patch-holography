"""Identify the mutual responses and predict the next resolved incident charge."""

from collections import Counter
import numpy as np
from ..unison_tally.meters import require
from ..unison_aperture.inverse import solve, Band, obs
from .ledger import rows_at, audit
from .law import COLUMNS


def calibration(P, W):
    x, y, z = P
    return [2 * W, -2 * x * y, -2 * y * z, -2 * z * x, x * x + y * y + z * z - W * W]


def predict(solution, P, W, i, j, momentum, energy):
    R, x, y, z = solution
    U = R + W
    mass = (energy - momentum) * (energy + momentum)
    if mass.l <= 0:
        return
    g = [[1, x, z], [x, 1, y], [z, y, 1]]
    # Momentum of body is minus the accumulated pressure.
    L = -sum(P[k] * g[k][j] for k in range(3)) - momentum * g[i][j]
    c = -sum(P[k] * g[k][i] for k in range(3))
    S = U + energy
    B = mass + energy * U + momentum * c
    D = (S + L) * (S - L)
    rad = B * B - D * mass
    if rad.h < 0:
        return "capture"
    if rad.l <= 0 or D.l <= 0:
        return
    p = (B * L + S * rad.root()) / D
    if p.h <= 0:
        return "capture"
    if p.l <= 0 or p.width() > 0.02:
        return
    return p, (p * p + mass).root()


def estimate(panel, c, home, examples, mode, solutions=None):
    P = [Band(0) for _ in range(3)]
    W = Band(0)
    eq = []
    solution = None
    for row in panel:
        h = row[3:6]
        obsq = row[102:-2].reshape(3, COLUMNS[mode])
        if mode != "isolated":
            for k, r in enumerate(obsq):
                P[k] -= obs(r[7] / 1e6)
                W += obs(r[8] / 1e6)
        if h.sum() == 0 and not np.any(obsq[:, 7:9]):
            continue
        require(int(h.sum()) == int(obsq[:, 6].sum()), "bids")
        if solution is not None and h.sum() == 1000000:
            i, j = int(h.argmax()), int(obsq[:, 6].argmax())
            c["offer"] += 1
            r = predict(
                solution, P, W, i, j, obs(obsq[i, 0] / 1e6), obs(obsq[i, 1] / 1e6)
            )
            if r is not None:
                flag = obsq[:, 5].sum() != 0
                match = (
                    flag
                    if r == "capture"
                    else not flag
                    and all(
                        (v - obs(w / 1e6)).admits(0) for v, w in zip(r, obsq[j, 2:4])
                    )
                )
                c["trap" if r == "capture" else "go"] += 1
                c["match" if match else "miss"] += 1
                examples.append(
                    dict(
                        home=home,
                        mark=int(row[0]),
                        solution=[v.values() for v in solution],
                        forecast=r if r == "capture" else [s.values() for s in r],
                        out=obsq[j, 2:4].tolist(),
                        match=bool(match),
                    )
                )
            return
        if obsq[:, 5].sum() != 0:
            break
        for k, r in enumerate(obsq):
            if h[k]:
                P[k] += obs(r[0] / 1e6)
                W += obs(r[1] / 1e6)
            if r[4]:
                P[k] += obs(r[2] / 1e6)
                W -= obs(r[3] / 1e6)
        eq.append(calibration(P, W))
        if solution is None and len(eq) >= 4:
            z = solve(eq[-4:])
            if z is None or max(x.width() for x in z) > 0.02 or z[0].l <= 0:
                continue
            solution = z
            c["identified"] += 1
            R, x, y, z = solution
            det = 1 + 2 * x * y * z - x * x - y * y - z * z
            require(det.h >= 0, "inconsistent")
            c["rank3" if det.l > 0 else "tie"] += 1
            if solutions is not None:
                # The ring and second weighing readers require only
                # this prefix. Do not visit their test event here.
                solutions[home] = (int(row[0]), solution)
                return


def read(info, tape, name, arm, *, mode):
    c = Counter()
    examples = []
    for i in range(len(info["neighbors"])):
        rows = rows_at(tape["lab"][:, i], mode)
        estimate(rows[1:], c, i, examples, mode)
    return (
        dict(flow=audit(info, tape, mode, name), counts=dict(c), examples=examples),
        {},
    )
