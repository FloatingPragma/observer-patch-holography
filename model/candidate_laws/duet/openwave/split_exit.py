"""Infer the static response from return locations and holding clocks."""

from fractions import Fraction
from itertools import combinations
import json
from math import asin, exp, sqrt
from pathlib import Path

import numpy as np
from scipy.spatial.distance import pdist
from scipy.optimize import brentq

from model.candidate_laws.duet import candidate as law
from model.candidate_laws.duet.geometry import ball, clock
from model.candidate_laws.duet.openwave import dipole
from model.candidate_laws.duet.openwave.row_04 import pair
from model.candidate_laws.duet.receipts import same

RECEIPT = Path(__file__).with_suffix(".json")
P = exp((law.GAMMA - 3) / 16)
Z = exp(-1 / 32)
KAPPA = 2 * P / 165


def read_record(rows, entry, neighbors):
    edge, _, _ = pair.classify(rows, neighbors)
    assert edge == tuple(entry["edge"]) and entry["delivered"] == 20
    moves, expected = clock.trial(rows, entry)
    last = [0] * 20
    for row in rows:
        for i, t in zip(row["homes"], row["ticks"], strict=True):
            last[i] = max(t, last[i])
    # A prelaunch pooling is followed at its location by another split.
    (stop,) = [
        r
        for r in rows
        if 8 in r["after"]
        and all(last[i] == v for i, v in zip(r["homes"], r["ticks"], strict=True))
    ]
    winner = stop["homes"][stop["after"].index(8)]
    held = np.zeros(20, int)
    for i in range(20):
        previous = 0
        tape = []
        for r in rows:
            if i in r["homes"]:
                j = r["homes"].index(i)
                free = r is stop or 8 not in r["before"] + r["after"]
                tape.append((r["ticks"][j], r["before"][j], free))
        for t, v, free in sorted(tape):
            if free and v == 7:
                assert t > previous > 0
                held[i] += t - previous
            previous = t
    assert sum(held) == expected
    return edge, winner, held, moves


def sample(neighbors):
    trials = []
    for group in clock.archives().values():
        for key in clock.names(group):
            entry = group["manifest"]["runs"][key]
            trials.append(read_record(group["transfers"][key][::-1], entry, neighbors))
    opening, winners, held, moves = zip(*trials)
    launch = np.eye(20)[np.array(opening)].sum(axis=1)
    assert sum(moves) == 4656 and np.sum(held) == 133362
    return launch, np.eye(20)[list(winners)], np.array(held)


def solve(neighbors, z):
    pairs = list(combinations(range(20), 2))
    index = {ij: k for k, ij in enumerate(pairs)}
    h = np.zeros((190, 190))
    close = np.zeros((190, 20))
    membership = np.eye(20)[np.asarray(pairs)].sum(axis=1)
    for i, (a, b) in enumerate(pairs):
        for x, y in ((a, b), (b, a)):
            for v in neighbors[x]:
                if v == y:
                    h[i, i] += z
                    close[i, v] += z
                else:
                    h[i, i] += 1
                    h[i, index[tuple(sorted([y, v]))]] -= 1
    x = np.linalg.solve(h, np.column_stack((close, membership)))
    assert np.max(abs(h @ x - np.column_stack((close, membership)))) < 1e-12
    assert np.max(abs(x[:, :20].sum(axis=1) - 1)) < 1e-12 and np.min(x) > 0
    return membership, x[:, :20], x[:, 20:] / KAPPA, close.sum(axis=1) > 0


def projectors(n):
    c = n @ n.T
    # The odd part on the twenty sampled directions uses the dipole
    # and the two nonzero eigenspaces of the sampled cubic kernel.
    w, m = np.linalg.eigh((5 * c**3 - 3 * c) / 2)
    assert np.allclose(w[:13], 0, atol=1e-12)
    proj = np.stack((c * 3 / 20, m[:, 16:] @ m[:, 16:].T, m[:, 13:16] @ m[:, 13:16].T))
    assert np.allclose(proj @ proj, proj, atol=1e-12)
    assert np.allclose(proj.sum(axis=0), (np.eye(20) - (c < -0.999)) / 2, atol=1e-12)
    return proj


def features(n, opening, exit, held):
    a = opening @ n
    axis = a / np.linalg.norm(a, axis=1, keepdims=True)
    eind = exit @ n
    pro = projectors(n)
    template = opening @ pro

    def project(x):
        return np.einsum("kij,ij->ik", template, x)

    return np.column_stack(
        (
            np.einsum("ij,ij->i", axis, eind),
            KAPPA * project(held),
            project(opening - 2 * exit),
        )
    )


def decode(f, n):
    gains = f[..., 1:4] / f[..., 4:7]
    pole = np.eye(20)[13] - np.eye(20)[0]
    u = gains @ (projectors(n) @ pole)
    shell = n @ n[13]
    interior = u[..., shell > 0.99].mean(axis=-1)
    near = u[..., (shell > 0.5) & (shell < 0.99)].mean(axis=-1)
    far = u[..., (shell > 0.1) & (shell < 0.5)].mean(axis=-1)
    return np.concatenate(
        [f[..., :1], gains, np.stack((interior, near, far, far / near), axis=-1)],
        axis=-1,
    )


def describe(n, opening, exit, held):
    f = features(n, opening, exit, held)
    m = decode(f.mean(axis=0), n)
    # Stratify by archive and opening, four independent replicas each.
    diff = f.reshape(-1, 4, 7)
    dev = (diff - diff.mean(axis=1, keepdims=True)).reshape(f.shape)
    replicas = decode(f.mean(axis=0) - dev * (4 / 3) / len(f), n)
    blocks = replicas.reshape(-1, 4, len(m))
    se = np.sqrt(
        0.75 * np.sum((blocks - blocks.mean(axis=1, keepdims=True)) ** 2, axis=(0, 1))
    )
    return dict(mean=m.tolist(), se=se.tolist())


def chart(k, folded=False):
    r = sqrt((1 + sqrt(5) / 3) / 2)
    if k == 0:
        return r

    def value(u):
        t = sqrt(k) * u
        return (asin(t) - t * sqrt(1 - t * t)) / (t * t)

    return value(r) / (np.pi / k - value(1) if folded else value(1))


def transverse(a, b, n):
    # A transverse axis is fixed by the two launch bearings, up to sign.
    ij = np.nonzero(a)[1].reshape(-1, 2)
    d = n[ij[:, 0]] - n[ij[:, 1]]
    d /= np.linalg.norm(d, axis=1, keepdims=True)
    bisector = a @ n
    bisector /= np.linalg.norm(bisector, axis=1, keepdims=True)
    c = np.cross(bisector, d)
    return np.sum(b * ((d @ n.T) ** 2 - (c @ n.T) ** 2), axis=1)


def invert(a, b, t13, t0):
    # Only the launch, the final recipient and two named clock columns.
    u, _, rank, s = np.linalg.lstsq(a - 2 * b, KAPPA * (t13 - t0), rcond=1e-10)
    assert rank == 19 and abs(sum(u)) < 1e-11
    assert np.max(abs((a - 2 * b) @ u - KAPPA * (t13 - t0))) < 1e-11
    return u, float(s[-2])


def collect():
    _, adj, n = ball.bearings()
    opening, exit, held = sample(adj)
    assert len(held) == 240
    assert np.all(opening.reshape(60, 4, 20) == opening[::4, None, :])
    live = describe(n, opening, exit, held)
    swapped = describe(n, opening, exit, held[:, np.argmin(n @ n.T, axis=1)])
    assert np.allclose(live["mean"][1:7], -np.array(swapped["mean"][1:7]))
    membership, b, m, mask = solve(adj, Z)
    lap = 3 * np.eye(20)
    for i, row in enumerate(adj):
        lap[i, list(row)] = -1
    assert np.max(abs(membership - 2 * b - KAPPA * m @ lap)) < 1e-11
    a = membership[mask]
    u, s = invert(a, b[mask], m[mask, 13], m[mask, 0])
    _, alt, other, _ = solve(adj, 0.5)
    stable, _ = invert(a, alt[mask], other[mask, 13], other[mask, 0])
    assert np.max(abs(u - stable)) < 1e-11
    forecast = decode(features(n, a, b[mask], m[mask]).mean(axis=0), n)
    contrast = float(np.max(abs(alt - b)))
    assert contrast > 0.01
    # Compare only after inversion. No edge-work data enter the solve.
    targets = json.loads(dipole.RECEIPT.read_text())["work_potential"]
    levels = sorted(np.unique(np.round(n @ n[13], 9)), reverse=True)
    values = []
    for level, target in zip(levels, targets, strict=True):
        shell = u[np.isclose(n @ n[13], level)]
        assert np.max(abs(shell - float(Fraction(target)))) < 1e-11
        values.append(float(shell.mean()))
    assert np.max(abs(forecast[4:7] - values[:3])) < 1e-11
    first = b @ n
    second = np.einsum("ij,jk,jl->ikl", b, n, n).reshape(190, -1)
    gap = float(pdist(np.column_stack((first, second))).min())
    assert gap > 0.005
    bounds = [chart(k) for k in (0, clock.B, 1)]
    assert bounds[-1] > max(live["mean"][0], forecast[0])
    fitted = brentq(lambda k: chart(k, True) - forecast[0], 0.5, 1)
    angle = transverse(opening, exit, n).reshape(60, 4)
    exact = transverse(a, b[mask], n)
    assert np.ptp(exact) < 1e-11 and exact.min() > 0.038
    return dict(
        population=forecast.tolist(),
        trials=live,
        folded_fit=fitted,
        transverse=dict(
            prediction=float(exact.mean()),
            mean=float(angle.mean()),
            se=float(np.sqrt(angle.var(axis=1, ddof=1).mean() / 240)),
        ),
        swaps=swapped["mean"],
        two_clocks=values,
        singular=s,
        changed_reunion=contrast,
        charts=bounds,
        tail_bound=exp(-len(held) * (bounds[-1] - live["mean"][0]) ** 2 / 2),
        mean_ties=int(np.sum(pdist(first) < 1e-10)),
        second_ties=int(np.sum(pdist(second) < 1e-10)),
        joint_gap=gap,
    )


def verify():
    if not __debug__:
        raise RuntimeError("Use Python with assertions enabled")
    result = collect()
    if not same(result, json.loads(RECEIPT.read_text())):
        raise ValueError("Split exit predictions changed")
    return result


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
