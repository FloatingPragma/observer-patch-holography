"""Joint loop and first-transfer predictions on fresh, complete Thread runs."""

import json
from math import log
import sys

import numpy as np
from scipy.optimize import brentq

from ...chime import ports, sphere
from ...unison.candidate import appointments
from ...unison_loom import connection
from ...unison_weave.law import setup
from .. import window
from ..blind_release.read import rank_prob
from ..first_move.settings import isolated
from . import mix, settle

LIMIT = log(3000)
TOL = 1e-7


def high_source(h, lab, ends):
    low, high = ends.T
    words = sphere._codes(h).reshape(len(h["faces"]), -1, 3).transpose(1, 0, 2)
    hit = lab[:, high] == low[None, :, None]
    if not (hit.sum(-1) == 1).all():
        raise ValueError("ambiguous partner")
    w = (words[:, high] * hit).sum(-1).astype(int)
    a, b, x, y = (w // k % 3 for k in (27, 9, 3, 1))
    j = a - x
    if not np.array_equal(j, y - b):
        raise ValueError("charge mismatch")
    return tuple(j * (a + b == total) for total in (3, 1, 2))


def fields(h, lab, opening, native):
    """Both readers use prior transfers only. No closing or rate inputs."""
    if native:
        mesh = connection.Mesh(h)
        d, v, c = high_source(h, lab, mesh.ends)
        port = setup(h)[-1]
        z = np.expm1(1j * (np.sqrt(1 / 3) * opening / 2))[:, None, None]
        start = np.eye(5) + z * ports.P[port] + z.conj() * ports.Q[port]

        def advance(currents):
            link, e = start, np.zeros_like(start)
            for g in currents:
                link, e = mesh.step(link, e, g)
                yield connection.central(e), connection.channels(mesh.loops(link))

    else:
        mesh, d, v, c = mix.sources(h, lab)

        def advance(currents):
            path = mix.f.path(mesh, opening, currents)
            next(path)
            for traces, e, _ in path:
                yield e[:, :3, :3].trace(axis1=1, axis2=2).imag, traces

    paths = [advance(g) for g in (d + v + c, d + c, v + c, c)]
    for row in zip(*paths, strict=True):

        def both(items):
            full, double, vacancy, base = items
            return np.stack([full, double + vacancy - base])

        yield tuple(both(column) for column in zip(*row, strict=True))


def predictions(h, lab, opening):
    p = fields(h, lab, opening, False)
    q = fields(h, lab, opening, True)
    readings, errors = [], []
    for first, check in zip(p, q, strict=True):
        delta = max(
            float(np.max(abs(a - b))) for a, b in zip(first, check, strict=True)
        )
        if not np.isfinite(delta):
            raise ValueError("non-finite forecast")
        if delta > TOL:
            return readings, errors, delta
        readings.append(first)
        errors.append(delta)
    return readings, errors, None


def releases(head, n):
    count = len(head["faces"])
    code = sphere._codes(head).reshape(count, -1, 3).transpose(1, 0, 2)
    ballot = appointments(head)[1]
    for k, words in enumerate(code[:n]):
        loads = words[:, -1].astype(int) // 3 % 3
        for home in isolated(loads, head["neighbors"], ballot):
            yield k, home, int(loads[home]) - 1


def choices(h, rows, means):
    """Rows list zero-based closes. Output in peer order, then a miss."""
    k, home, q = rows.T
    pair = mix.f.field.layout(h).pair
    idx = np.full((len(h["faces"]),) * 2, -1, dtype=int)
    a, b = pair.T
    idx[a, b] = idx[b, a] = np.arange(len(pair))
    peers = np.asarray(h["neighbors"])[home]
    edge = idx[home[:, None], peers]
    if (edge < 0).any() or len(
        set(zip(k.repeat(3), edge.ravel(), strict=True))
    ) != edge.size:
        raise ValueError("overlapping closing readings")
    orientation = np.where(home[:, None] < peers, 1, -1) * q[:, None]
    signed = np.stack([orientation * m[k[:, None], edge] for m in means])
    return peers, signed


def probabilities(signed):
    covariance = np.broadcast_to(3 * np.eye(3), (signed.shape[1], 3, 3))

    def prob(x):
        return np.column_stack((rank_prob(x, covariance), np.full(len(x), 1 / 8)))

    full, additive = signed
    p = prob(full)
    return dict(
        full=p,
        additive=prob(additive),
        symmetric=(p + prob(-full)) / 2,
        uniform=np.broadcast_to([7 / 24, 7 / 24, 7 / 24, 1 / 8], p.shape),
    )


def observed(h, lab, rows, peers):
    code = sphere._codes(h).reshape(len(h["faces"]), -1, 3)
    result = []
    for (k, home, q), neighbors in zip(rows, peers, strict=True):
        t = k + 1
        outcome = 3
        for word, other in zip(code[home, t], lab[t, home], strict=True):
            a, b, x, y = (int(word) // p % 3 for p in (27, 9, 3, 1))
            (slot,) = np.flatnonzero(lab[t, other] == home)
            if int(code[other, t, slot]) != 27 * b + 9 * a + 3 * y + x:
                raise ValueError("receipt")
            if a != 1 + q or b != 1 or sorted([x, y]) != sorted([a, b]):
                raise ValueError("foreign arrival or invalid movement")
            if a != x:
                (outcome,) = np.flatnonzero(neighbors == other)
                break
        result.append(outcome)
    return np.array(result, dtype=int)


def extra(h, rate, rows, peers, y, p):
    faces = np.asarray(h["faces"])
    w = 6 / np.bincount(faces.ravel())
    cost = w * (1 - (rate[:, :, 0] + rate[:, :, 2]) / 5)
    by_home = cost[:, faces].sum(-1)
    values = by_home[rows[:, 0, None], peers]
    order = np.argsort(values, axis=1)
    if (np.diff(np.sort(values, axis=1), axis=1) == 0).any():
        raise ValueError("tied source reading")
    low, high = order[:, 0], order[:, 2]
    i = np.flatnonzero((y == high) | (y == low))
    wins = int(np.sum(y == high))
    odds = p[i, high[i]] / (p[i, high[i]] + p[i, low[i]])

    def against(d):
        return float(np.logaddexp(np.log1p(-odds), np.log(odds) + d).sum() - wins * d)

    def bound(sign):
        if (sign < 0 and wins == 0) or (sign > 0 and wins == len(i)):
            return None
        x = sign
        while against(x) < LIMIT:
            x *= 2
        return float(brentq(lambda z: against(z) - LIMIT, min(x, 0), max(x, 0)))

    return dict(
        high=wins,
        low=int(len(i) - wins),
        expected_high=float(odds.sum()),
        log_odds_bounds=[bound(-1), bound(1)],
    )


def ratio(score, expected):
    return dict(
        log_ratio=float(score),
        expected=float(expected),
        verdict="full"
        if score > LIMIT
        else "control"
        if score < -LIMIT
        else "unresolved",
    )


def one(h, t):
    need = min(96, h["passes"] - 1)
    if need <= 0:
        return dict(writes=h["passes"], labels=0)
    head, tape = window.through(h, t, need)
    readings, errors, stop = predictions(
        head, tape["lab"], tape["lo"][0] - tape["hi"][0]
    )
    n = len(readings)
    out = dict(
        writes=h["passes"],
        labels=n,
        max_difference=max(errors, default=None),
        stopped_difference=stop,
    )
    if not n:
        return out
    means, loops = [np.stack(series, axis=1) for series in zip(*readings, strict=True)]
    full, additive = loops
    delta = full - additive
    measured = t["rate"][1 : n + 1]
    out["loop"] = ratio(
        np.sum((measured - (full + additive) / 2) * delta) / 3,
        np.sum(delta * delta) / 6,
    )
    out["readings"] = int(measured.size)
    rows = np.array(list(releases(head, n)), dtype=int)
    out["trials"] = len(rows)
    if not len(rows):
        return out
    peers, signed = choices(head, rows, means)
    models = probabilities(signed)
    p = models.pop("full")
    y = observed(h, t["lab"], rows, peers)
    out["double"] = int(sum(rows[:, 2] > 0))
    out["miss"] = int(sum(y == 3))
    out["home0"] = int(sum(rows[:, 1] == 0))
    out["motion"] = {}
    for name, r in models.items():
        ll = np.log(p / r)
        out["motion"][name] = ratio(ll[np.arange(len(rows)), y].sum(), np.sum(p * ll))
    out["extra"] = extra(head, t["rate"][:n], rows, peers, y, p)
    return out


def report(larger=False, repeat=False):
    if repeat:
        args = settle.HOLD, settle.STAY, settle.stay_pin()
    elif larger:
        args = settle.THREE, settle.LARGER, settle.larger_pin()
    else:
        args = settle.MOTION, settle.LAUNCH, settle.launch_pin()
    return {k: one(h, t) for k, h, t in settle.verified(*args)}


if __name__ == "__main__":
    print(
        json.dumps(
            report("--larger" in sys.argv, "--repeat" in sys.argv),
            indent=2,
            allow_nan=False,
        )
    )
