"""A joint timing test on the same recorded departures and measured hand signs."""

from math import log, pi, sqrt
import json
import numpy as np

from ...chime import memory, ports, sphere
from ...unison_spindle.law import RATIO
from ..natural_return.read import follow
from ..turnaround import forecast
from . import packet

PAD = 1e-7
LIMIT = log(400.0)
W = pi / 6
FILES = {
    "1963001": "e2569319848a2a5360a954d8801f193d3687086b4958b526cdb3ebf268616bec",
    "1973001": "d2d58b71f02cbaa3dbaeb488024b9cf0bb6eeb138fb1610b3f04a4480e59e998",
}
# Counts of moving, resting intervals, then the squared radar budget.
WITNESS = {"1963001": [[2, 0, 2], [1, 2, 2]], "1973001": [[2, 0, 1], [2, 1, 2]]}
POINTS = np.array(
    [
        [1.0, 1.0],
        [0.0, 0.0],
        [0.0, 1.0],
        [1.0, 0.0],
        [0.5, 1.0],
        [sqrt(0.5), 1.0],
        [0.37, 0.81],
        [1.2, 1.7],
        [2.0, 2.0],
    ]
)


def read(key):
    path = packet.HERE / "view" / f"L3-{key}.npz"
    if packet.s.s.digest(path) != FILES[key]:
        raise ValueError("incorrect verified extract")
    with np.load(path, allow_pickle=False) as data:
        return (
            json.loads(data["head"].item()),
            {k: data[k] for k in ("lab", "lo", "hi")},
            data["sign"],
        )


def routes(h, lab):
    ends = [
        dict(zip(n, map(int, ids), strict=True))
        for n, ids in zip(h["neighbors"], memory.chart(h)[2], strict=True)
    ]
    codes = sphere._codes(h).reshape(len(ends), -1, 3)
    found = []
    for i, load in enumerate(h["initial_loads"]):
        if load == 1:
            continue
        row = follow(i, load - 1, codes, lab, ends)
        if row is None:
            continue
        moving = set()
        for t, _, _, _, _, _, word, _ in row["events"]:
            a, b, x = (word // k % 3 for k in (27, 9, 3))
            if abs(a - b) == 2:
                break
            if a != x:
                if b != 1:
                    raise ValueError("like encounter misclassified")
                moving.add(t)
        if len(moving - {row["t"]}) >= 2:
            found.append(
                dict(**row, moving=sorted(moving), dwell=[], launch=[], reply=[])
            )
    if len({(r["t"], r["j"]) for r in found}) != len(found):
        raise ValueError("duplicate detector")
    return found


def polynomial(row, seq):
    """Triplet powers in moving and stationary turns. One doublet phase."""
    live = set(row["moving"])
    m = len(live)
    n = row["t"] - m
    axis = np.outer(ports.N[1], ports.N[1])
    tangent = np.eye(3) - axis
    v = np.zeros((3, m + 1, n + 1), complex)
    v[:, 0, 0] = forecast.field.RESET[:3]
    d = forecast.field.RESET[3:]
    t = 0
    for name, gate, _ in seq:
        if name == "free":
            t += 1
            j = 1 if t in live else 2
            if np.max(abs(v.take(-1, axis=j))) > 1e-14:
                raise ValueError("degree exceeded")
            keep = axis @ v.reshape(3, -1)
            advance = tangent @ np.roll(v, 1, axis=j).reshape(3, -1)
            v = (keep + advance).reshape(v.shape)
        else:
            v = (gate[:3, :3] @ v.reshape(3, -1)).reshape(v.shape)
            d = gate[3:, 3:] @ d
    if t != row["t"]:
        raise ValueError("lost an interval")
    terms = {idx: value / sqrt(2) for idx, value in np.ndenumerate(v[0])}
    terms[m * RATIO, n * RATIO] = d[0] * (-1j if row["j"] % 2 else 1) / sqrt(2)
    return terms


class Response:
    def __init__(self, rows, poly):
        keys = sorted(set().union(*(a.keys() for a in poly)))
        self.coefficient = np.array([[a.get(k, 0.0) for k in keys] for a in poly])
        self.frequency = -1j * W * np.array(keys)
        self.length = np.array(
            [[len(r["moving"]), r["t"] - len(r["moving"])] for r in rows]
        )

    def evaluate(self, points):
        z = np.exp(self.frequency @ np.asarray(points).T)
        a = self.coefficient @ z
        return abs(a) ** 2, [
            2 * (a.conj() * (self.coefficient @ (q[:, None] * z))).real
            for q in self.frequency.T
        ]


class Test:
    def __init__(self, response, y, rows, key):
        self.response = response
        self.y = y[:, None]
        p = response.evaluate([[1.0, 1.0]])[0][:, 0]
        self.p = p
        nominal = np.where(y > 0, p, 1 - p)
        if np.min(nominal) <= PAD or not np.isin(y, [-1, 1]).all():
            raise ValueError("invalid probability")
        self.numerator = float(np.log(nominal - PAD).sum())
        witnesses = np.array(WITNESS[key])
        self.cuts = witnesses[:, :2] / np.sqrt(witnesses[:, 2:])

    def loss(self, points, radii):
        p, grad = self.response.evaluate(points)
        q = np.where(self.y > 0, p, 1 - p) + PAD
        value = self.numerator - np.log(q).sum(0)
        # Tangent upper bound for log. Free rotations have spectral
        # diameter W*RATIO. Remove an overall phase from each increment.
        dz = (self.response.length @ radii) * W * RATIO / 2
        a = np.maximum(q, min(0.06, 2 * max(radii)))
        tangent = (np.log(a) + (q - a) / a).sum(0)
        linear = sum(
            r * abs((self.y * g / a).sum(0)) for g, r in zip(grad, radii, strict=True)
        )
        remainder = (2 * dz[:, None] ** 2 / a).sum(0)
        return value, self.numerator - tangent - linear - remainder - 1e-7

    def cost(self, points):
        return np.max(points @ self.cuts.T, axis=1) ** 2

    def enclose(self, fixed=False, depth=13):
        centre = np.array([[1.0, 1.0]])
        radii = np.array([1.0, 0.0 if fixed else 1.0])
        shifts = np.array(
            [[-1, 0], [1, 0]] if fixed else [[-1, -1], [-1, 1], [1, -1], [1, 1]]
        )
        lo = hi = np.ones(2)
        best = centre[0]
        score = float(self.cost(centre)[0])
        visits = 0
        for level in range(depth + 1):
            visits += len(centre)
            vals, bounds = np.hstack(
                [
                    np.vstack(self.loss(x, radii))
                    for x in np.array_split(centre, (len(centre) + 127) // 128)
                ]
            )
            if np.any(bounds > vals + 1e-7):
                raise ValueError("invalid envelope")
            valid = centre[vals <= LIMIT]
            if len(valid):
                lo = np.minimum(lo, valid.min(0))
                hi = np.maximum(hi, valid.max(0))
                costs = self.cost(valid)
                if costs.min() < score:
                    score = float(costs.min())
                    best = valid[costs.argmin()]
            left = centre - radii
            right = centre + radii
            outside = np.any((left < lo) | (hi < right), axis=1) | (
                self.cost(left) < score
            )
            keep = centre[outside & (bounds <= LIMIT)]
            if level == depth or not len(keep):
                minimum = score
                if len(keep):
                    lo = np.minimum(lo, (keep - radii).min(0))
                    hi = np.maximum(hi, (keep + radii).max(0))
                    minimum = min(score, float(self.cost(keep - radii).min()))
                return dict(
                    moving=[lo[0], hi[0]],
                    rest=[lo[1], hi[1]],
                    budget=[minimum, score],
                    witness=best.tolist(),
                    boxes=visits,
                )
            radii /= 2
            centre = (keep[:, None, :] + shifts * radii).reshape(-1, 2)

    def summary(self):
        law = np.ones(1)
        for p in self.p:
            law = np.convolve(law, [1 - p, p])
        plus = int(sum(self.y[:, 0] > 0))
        return dict(
            n=len(self.y),
            plus=plus,
            expected=float(self.p.sum()),
            tail=float(min(1.0, 2 * min(law[: plus + 1].sum(), law[plus:].sum()))),
            fixed=self.enclose(True),
            joint=self.enclose(),
            point_score=self.loss(POINTS, [0.0, 0.0])[0].tolist(),
        )


def calculate(key):
    h, t, y = read(key)
    rows = routes(h, t["lab"])
    seqs = forecast.transforms(h, t, rows)
    poly = [polynomial(row, seq) for row, seq in zip(rows, seqs, strict=True)]
    from . import independent

    ref = independent.probabilities(h, t, rows, POINTS)
    p = Response(rows, poly).evaluate(POINTS)[0]
    err = float(np.max(abs(p - ref)))
    if err > PAD:
        raise ValueError("independent hand forecasts diverge")
    out = dict(max_error=err)
    for name, flag in [("clean", False), ("routed", True)]:
        ids = [i for i, r in enumerate(rows) if flag or not r["ambiguous"]]
        cohort = [rows[i] for i in ids]
        model = Response(cohort, [poly[i] for i in ids])
        signs = np.array([y[r["t"] - 1, r["j"]] for r in cohort])
        out[name] = Test(model, signs, cohort, key).summary()
    return out


if __name__ == "__main__":
    print(json.dumps({k: calculate(k) for k in FILES}, indent=2, allow_nan=False))
