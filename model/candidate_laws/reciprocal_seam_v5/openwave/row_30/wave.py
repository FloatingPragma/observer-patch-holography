"""One binary receiver, independent spatial and temporal stops on a v5 path."""

import json
from itertools import pairwise
from math import acos, asin, cos, pi, sin, sqrt
from pathlib import Path

import numpy as np
from scipy.linalg import expm

from ... import dynamics as v
from ...research.holography.receivers import glue, stream
from ..world.frames import admit

OUT = Path(__file__).with_suffix(".json")
PATH = [
    1597150000 + j
    for j in (1118, 1119, 1117, 1114, 1115, 1113, 790, 796, 785, 1106, 1107, 1105)
]
K = (0.0, 0.025, -0.025, 0.05, -0.05, 0.1, -0.1, 0.4, -0.4)
SENSOR = 6
EPS = 1e-9


def registration():
    run = stream.read_verified("manifest.json", stream.PIN, stream.ROOT)
    name = "catalogue/central.json"
    sha = run["files"][stream.SLICE + "/" + name]["sha256"]
    visits = {
        tuple(sorted(e["owners"])): e["depth"]
        for e in stream.read_verified(name, sha, stream.ROOT)
        if e["kind"] != "abstain"
    }
    table = json.loads((stream.HERE / "central.json").read_text())
    assert table["manifest_sha256"] == stream.PIN and table["central_sha256"] == sha
    records = {r["key"]: (r["versions"], x) for r, x in table["report"]}
    versions, points = map(np.array, zip(*(records[h] for h in PATH), strict=True))
    np.testing.assert_array_equal(versions, admit(PATH))
    np.testing.assert_array_equal(
        abs(points[:, None] - glue.ORIGINS).max(axis=2), versions
    )
    chain = [tuple(sorted(k)) for k in pairwise(PATH)]
    chords = {e for e in visits if set(e) <= set(PATH)} - set(chain)
    assert chords == {tuple(sorted((PATH[0], PATH[j]))) for j in (5, 9)}
    return {
        "manifest_sha256": stream.PIN,
        "central_sha256": sha,
        "homes": PATH,
        "depths": [visits[e] for e in chain],
        "opening_counts": versions.tolist(),
        "positions": (points[:, 1:] - points[:, :1]).tolist(),
    }


class Guide:
    def __init__(self, reg, f):
        self.f = f
        order = sorted(range(11), key=reg["depths"].__getitem__)
        # The active links are oriented along the guide. Sector words use sorted addresses.
        ids = [sorted(PATH).index(h) for h in PATH]
        edges = [(ids[j], ids[j + 1]) for j in order]
        if f is None:
            mark, bg, base = 2, 1, np.arange(1, 12)
        else:
            mark, bg = 5, 4
            base = np.array([f if j % 2 == 0 else -3 - f for j in range(11)])
            base[0] = 3 + 4 * f  # honor both unused central chords
        labels = dict.fromkeys(ids, bg)
        labels[ids[0]] = mark
        s = v.Sector(edges, labels, base[order])
        permutation = np.argsort([ids.index(w.index(mark)) for w in s.words])
        self.exterior = [int(s.exterior[i]) for i in ids]
        assert self.exterior[0] == -self.exterior[5] - self.exterior[9]
        tape = None
        for w, links in zip(s.words, s.fluxes, strict=True):
            [((z, e, u), weight)] = v.primary(w, edges, links).items()
            assert (z, e, weight) == (w, links, 1) and (tape is None or tape == u)
            tape = u
        self.calendar = [sorted(order[k] for k in group) for group in s.layers]
        assert self.calendar == [[0, 4, 8], [1, 3, 5, 7, 9], [2, 6, 10]]
        self.steps = [
            expm(-1j * s._generator(m))[np.ix_(permutation, permutation)]
            for m in s.layers
        ]
        self.field = np.diag(np.exp(-1j * s.electric[permutation]))
        self.d = 0 if f is None else (2 * f + 3) / 72

    def matrix(self, n, field_only=False):
        u = np.eye(12)
        for t in range(n):
            u = (self.field if field_only else self.steps[t % 3]) @ u
        return u

    def terminal(self, k, mark=False, field_only=False):
        # Three prepared rays. Supply the inverse first layer at launch only.
        phase = np.exp(
            1j * ((pi + k) * np.arange(6).repeat(2) + self.d * np.tile([0, 1, 1, 0], 3))
        )
        probes = np.array([[1, 1, sqrt(2)], [1, 1j, 0]], complex) / sqrt(2)
        source = self.steps[0].conj().T @ (
            phase[:, None] * np.tile(probes, (6, 1)) / sqrt(6)
        )
        rows = []
        for n in (1, 2, 4, 5, 7, 8):
            amp = self.matrix(n, field_only)[SENSOR, :, None] * source
            # If the starting cell was copied, add its branches in probability.
            if mark:
                y = (abs(amp.reshape(6, 2, 3).sum(axis=1)) ** 2).sum(axis=0)
            else:
                y = abs(amp.sum(axis=0)) ** 2
            rows.append(y.tolist())
        return rows

    def sharp(self):
        return [float(abs(self.matrix(n)[SENSOR, SENSOR]) ** 2) for n in (4, 7)]

    def visits(self):
        """Same charged guide, isolated sender and mirror readings on separate copies."""
        u = [self.matrix(n) for n in range(35)]
        marks = []
        for j in range(1, 12):
            first = next(n for n, m in enumerate(u) if abs(m[j, 0]) > 1e-8)
            n = next(
                t
                for t in range(first, len(u))
                if abs((u[t] @ u[first].conj().T)[0, j]) > 1e-8
            )
            relay = (u[n] @ u[first].conj().T)[0, j] * u[first][j, 0]
            marks.append([first, n, float(abs(relay) ** 2)])
        return marks


def frames(rows):
    p = 12 * np.asarray(rows) - 1
    return np.array([np.stack([x, y, np.cross(x, y)]) for x, y in p.reshape(3, 2, 3)])


def signed(rows):
    u = 12 * np.asarray(rows)[1] - 1
    return complex(u[1], -u[0])


def frequency(rows):
    # Only the last four dates.
    _, a, b = frames(rows)
    rot = np.linalg.solve(a, b)
    return asin(np.linalg.norm(rot - np.eye(3)) / sqrt(8))


def invert(sharp):
    a, b = sharp
    p = 1 - sqrt(a)
    offset = sqrt(((1 - p * p) ** 2 - b) / (8 * p * (1 - p)))
    return p, acos(p + offset)


def study(reg, f, speed):
    g = Guide(reg, f)
    sharp = g.sharp()
    p, gap = invert(sharp)
    zero = g.terminal(0)
    scans = []
    for k in K:
        rows = g.terminal(k)
        angle = float(np.angle(signed(rows) / signed(zero)))
        freq = frequency(rows)
        predicted = gap * gap + speed * angle**2
        exact = acos(cos(gap) - p * (1 - cos(angle)))
        scans.append(
            {
                "launch": k,
                "rates": rows,
                "k": angle,
                "omega": freq,
                "discrete": exact,
                "squared_relative": freq**2 / predicted - 1,
            }
        )
    w = np.hypot(pi / 4, g.d)
    a = cos(w) + 1j * g.d * sin(w) / w
    return {
        "field": f,
        "exterior": g.exterior,
        "calendar": g.calendar,
        "echoes": g.visits(),
        "sharp": sharp,
        "hop": p,
        "gap": gap,
        "skip_wait_gap": acos(p + (a * a).real),
        "measurements": scans,
        "marked": g.terminal(0.1, mark=True),
        "field_only": g.terminal(0.1, field_only=True),
    }


def report():
    reg = registration()
    neutral = Guide(reg, None).sharp()
    speed = 1 - sqrt(neutral[0])
    return {
        "registration": reg,
        "neutral": neutral,
        "speed_squared": speed,
        "arms": [study(reg, f, speed) for f in (-1, 0)],
    }


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
