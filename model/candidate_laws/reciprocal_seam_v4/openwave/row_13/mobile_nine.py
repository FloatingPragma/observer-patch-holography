"""The neutral nine on ten free holders, with an actual vacancy."""

from hashlib import sha256
from itertools import permutations
from pathlib import Path

import numpy as np
from scipy.linalg import expm, schur

from . import steady_pair as s

m = s.p.e.m
STOPS = (0, 14, 27)


def lift():
    """Substitute U0+0U in the two neutral slots of every word."""
    (old, stride, _, _), v = s.source()
    w = np.repeat(old, 2, axis=0)
    slots = np.where(old == 4)[1]
    w[np.arange(len(w)), slots] = 0
    codes = w @ stride
    order = codes.argsort()
    w = w[order]
    cuts = np.cumsum(np.asarray(m.Q)[w], axis=1)
    assert np.all(np.diff(codes[order]) > 0) and not cuts[:, -1].any()
    y = np.repeat(v.reshape(-1, 5, 2), 2, axis=0)[order] / np.sqrt(2)
    return (w, stride, codes[order], cuts), y, order


def receiver(data, signs):
    w, _, _, cuts = data
    vacancy = np.where(w == 0)[1]
    occupied = np.where(w != 0)[1].reshape(-1, 9)
    centre = occupied[:, 4]
    assert np.array_equal(centre, np.rint(occupied.mean(1)))
    rank = w[w != 0].reshape(-1, 3, 3)
    layout = ((rank == 1).sum(2) == 2).all(1)
    # The vacancy sits immediately between the two positives of one tag.
    sites = np.where(w == 1)[1].reshape(-1, 6)
    between = (
        (sites[:, ::2] + 1 == vacancy[:, None])
        & (sites[:, 1::2] - 1 == vacancy[:, None])
    ).any(1)
    charge = np.diff(cuts, axis=1, prepend=0) / 3
    dist = abs(np.arange(10) - centre[:, None])
    core = (charge * (dist == 0)).sum(1)
    shell = (charge * (dist == 2)).sum(1)
    even = np.eye(5)
    for k in (0, 2, 4):
        even = even @ (np.eye(5) + signs[k]) / 2

    def reports(y):
        p = (abs(y) ** 2).sum(1)
        t = (abs(even @ y) ** 2).sum(1) * layout[:, None]
        out = dict(tag=t.sum(0), straddle=t[between].sum(0))
        for j, name in [(4, "left"), (5, "right")]:
            ok = centre == j
            for suffix, prob in [("", p), ("_tag", t)]:
                out[name + suffix] = prob[ok].sum(0)
                out[name + suffix + "_core"] = core[ok] @ prob[ok]
                out[name + suffix + "_shell"] = shell[ok] @ prob[ok]
            out[name + "_layout"] = p[ok & layout].sum(0)
        return {k: np.rint(s.UNIT * v).astype(int).tolist() for k, v in out.items()}

    return reports


def crossings(data, y, signs, step, minority=4):
    """Measure each charged tag before C, then ask whether it reached the other side."""
    w, _, _, cuts = data
    groups = w[w != 0].reshape(-1, 3, 3)
    good = ((groups == 1).sum(2) == 2).all(1)
    location = np.where(w == 0)[1]
    assert minority in (4, 5) and np.all((w == minority).sum(1) == 1)
    labels = (groups == minority).any(2)
    even = np.eye(5)
    for k in (0, 2, 4):
        even = even @ (np.eye(5) + signs[k]) / 2
    records = []
    for centre in (4, 5):
        before = (location > 4) if centre == 4 else (location < 5)
        charge = np.diff(cuts, axis=1, prepend=0)[:, centre] / 3
        cross_charge = np.diff(cuts, axis=1, prepend=0)[:, 9 - centre] / 3
        blocked = (8, 0)
        rates = []
        core = np.zeros(4)
        for label in labels.T:
            selected = good & label
            branch = (even @ y) * (selected & before)[:, None, None]
            # The controller stores this success, side and charge order. No
            # projection onto the original lines is made after the first record.
            off = branch.copy()
            step(off, blocked)
            assert np.linalg.norm(off[~before]) < 1e-12
            step(branch, s.LAYERS[2])
            moved = branch * (~before)[:, None, None]
            assert (
                np.linalg.norm(moved - (even @ moved) * selected[:, None, None]) < 1e-12
            )
            p = (abs(moved @ s.probes()) ** 2).sum(1)
            rates.append(np.rint(p.sum(0) * s.UNIT).astype(int).tolist())
            core += cross_charge @ p
            # Independent sharp flux formula for the successful branch.
            incident = selected & (location == 9 - centre)
            field = cuts[:, 4]
            shifted = field + (2 * centre - 9) * (3 * charge)
            freq = np.hypot(s.G, (field**2 - shifted**2) / 216)
            hop = (s.G * np.sin(freq) / freq) ** 2
            prob = (abs((even @ y) @ s.probes()) ** 2).sum(1)
            assert np.max(abs(p.sum(0) - (incident * hop) @ prob)) < 1e-11
            assert (
                np.max(abs(cross_charge @ p - (incident * hop * charge) @ prob)) < 1e-11
            )
        records.append(
            {
                "start": centre,
                ("by_upper" if minority == 4 else "by_lower"): rates,
                "core": np.rint(core * s.UNIT).astype(int).tolist(),
            }
        )
    return records


def half(n, start, upper):
    """One alternating determinant, one lower, specified upper and vacancy counts."""
    words = sorted(
        set(permutations((1, 1, 1, 5) + (4,) * upper + (0,) * (n - 4 - upper)))
    )
    w = np.asarray(words)
    col = {x: k for k, x in enumerate(words)}
    cost = (np.cumsum(np.asarray(m.Q)[w], axis=1) ** 2).sum(1) / 108
    eye = np.eye(len(w))
    u = eye
    d = 0
    for layer in s.LAYERS:
        h = np.diag(cost)
        for edge in layer:
            j = edge - start
            if 0 <= j < n - 1:
                y = w.copy()
                y[:, [j, j + 1]] = w[:, [j + 1, j]]
                swap = eye[[col[tuple(row)] for row in y]]
                swap[(w[:, j] == 1) & (w[:, j + 1] == 1)] *= -1
                h += s.G * (eye - swap)
        d = d + u.conj().T @ h @ u
        u = expm(-1j * h) @ u
    t, v = schur(u, output="complex")
    z = t.diagonal()
    p = np.einsum("ik,ik->k", v.conj(), d @ v).real
    assert np.linalg.norm(u @ v - v * z) < 1e-11
    assert np.linalg.norm(v.conj().T @ v - eye) < 1e-11
    gap = (abs(z[:, None] - z) + eye).min()
    assert gap > 0.00068 and np.linalg.norm(d, 2) < 9
    return dict(
        size=len(w),
        chord=round(float(gap) * s.UNIT),
        sweep=round(float(np.linalg.eigvalsh(d)[0]) * s.UNIT),
        stationary=round(float(p.min()) * s.UNIT),
    )


def read(mounted=False):
    data, y, order = lift()
    chart = s.wiring(mounted)
    g = s.Guide()
    r = receiver(data, g.signs)
    turns = [(np.eye(5) + a - 1j * (np.eye(5) - a)) / 2 for a in g.signs]
    gates = [m.gate(k, data, turns) for k in range(9)]
    drift = np.exp(-1j * (data[-1] ** 2).sum(1) / 108)[:, None, None]

    def step(t, row):
        t *= drift
        for k in row:
            gates[k](t)

    x = g.data[0]
    v = s.source()[1]
    stops = []
    start = y.copy()
    for row in s.LAYERS:
        stops.append(r(y @ s.probes()))
        if row == s.LAYERS[2]:
            paired = crossings(data, y, g.signs, step)
        step(y, row)
        v = g.layer(row) @ v
        embedded = np.repeat(v.reshape(len(x), 5, 2), 2, axis=0)[order] / np.sqrt(2)
        assert np.linalg.norm(y - embedded) < 1e-10
    z = np.diag(start.reshape(-1, 2).conj().T @ y.reshape(-1, 2))
    assert np.linalg.norm(y - start * z) < 1e-10

    run = start @ s.probes()[:, 3:]
    motion = []
    for n in range(STOPS[-1] + 1):
        if n in STOPS:
            motion.append(dict(sweeps=n, **{k: v[0] for k, v in r(run).items()}))
        if n < STOPS[-1]:
            for row in s.LAYERS:
                step(run, row)

    divisions = []
    for n, j in [(4, 0), (5, 0), (5, 1), (6, 1)]:
        divisions.append(
            dict(cut=n, left_uppers=j, left=half(n, 0, j), right=half(10 - n, n, 1 - j))
        )
    return dict(
        **chart,
        source_sha256=sha256(
            Path(s.__file__).with_suffix(".json").read_bytes()
        ).hexdigest(),
        unit=s.UNIT,
        panels=stops,
        paired=paired,
        motion=motion,
        divisions=divisions,
    )


verify = s.replay("panels", "motion", "divisions", "paired")

if __name__ == "__main__":
    s.p.e.cli(read, __file__, verify=verify)
