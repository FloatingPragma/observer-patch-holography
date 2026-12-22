"""Continuous joint clock comparison using the probability polynomial of each read."""

from concurrent.futures import ProcessPoolExecutor
import json
from math import log, pi, sqrt
from pathlib import Path
import sys

import numpy as np

from ...chime import ports
from ...unison_spindle.law import RATIO
from . import forecast, observe, prepare, score

W = pi / 6
PAD = score.PAD
HERE = prepare.HERE
SIDE = 2.0
DEPTH = 11
LIMIT = log(100.0)
INDEX = np.array(
    [(i, j) for i in range(5) for j in range(6)]
    + [(4 * RATIO, m * RATIO) for m in range(1, 6)]
)


def timed(sequence):
    """A movement is read from the actual swaps, independently of the timetable."""
    starts = [i for i, (k, _, _) in enumerate(sequence) if k in ("idle", "free")]
    kinds = []
    for i, end in zip(starts, starts[1:] + [len(sequence)], strict=True):
        n = sum(k == "cross" for k, _, _ in sequence[i:end])
        if n > 1 or (n and sequence[i][0] == "idle"):
            raise ValueError("ambiguous velocity")
        kinds.extend(["move" if n else sequence[i][0]] + [None] * (end - i - 1))
    if kinds.count("move") != 4 or not 1 <= kinds.count("idle") <= 5:
        raise ValueError("unexpected trajectory")
    return kinds


def polynomial(seq, place):
    """Separate triplet powers of each variable. The doublet rotates as a scalar."""
    axis = np.outer(ports.N[1], ports.N[1])
    slow = np.eye(3) - axis
    poly = np.zeros((3, 5, 6), complex)
    poly[:, 0, 0] = forecast.field.RESET[:3]
    other = forecast.field.RESET[3:]
    kinds = timed(seq)
    for kind, (_, gate, _) in zip(kinds, seq, strict=True):
        if kind in ("move", "idle"):
            shifted = np.roll(poly, 1, axis=1 if kind == "move" else 2)
            if (
                np.max(abs(shifted[:, 0, :] if kind == "move" else shifted[:, :, 0]))
                > 1e-12
            ):
                raise ArithmeticError("polynomial overflow")
            poly = (axis @ poly.reshape(3, -1) + slow @ shifted.reshape(3, -1)).reshape(
                poly.shape
            )
        else:
            poly = (gate[:3, :3] @ poly.reshape(3, -1)).reshape(poly.shape)
            other = gate[3:, 3:] @ other
    coeff = np.zeros(len(INDEX), complex)
    coeff[:30] = poly[0].ravel()
    m = kinds.count("idle")
    coeff[29 + m] = (-1j if place % 2 else 1) * other[0]
    return coeff / np.sqrt(2), m


def build(job):
    seed, root = job
    info, tape, signs, _ = prepare.read(seed, root)[0]
    rows = observe.routes(info, tape["lab"])
    head, meter = score.inputs(info, tape, max(r["t"] for r in rows))
    seqs = forecast.transforms(head, meter, rows)
    data = []
    for r, seq in zip(rows, seqs, strict=True):
        c, m = polynomial(seq, r["j"])
        data.append((c, m, int(signs[r["t"] - 1, r["j"]]), r["j"], r["t"]))
    return data


def probabilities(c, points):
    freq = -1j * W * INDEX
    z = np.exp(freq @ np.array(points).T)
    a = c @ z
    return abs(a) ** 2, [(2 * a.conj() * (c @ (f[:, None] * z))).real for f in freq.T]


def collect(root):
    saved = json.loads((HERE / "results.json").read_bytes())
    if prepare.digest(root / "manifest.json") != saved["manifest"]:
        raise ValueError("unrecognized archive")
    with ProcessPoolExecutor(max_workers=3) as pool:
        blocks = pool.map(build, [(s, root) for s in prepare.STARTS])
        rebuilt = [row for group in blocks for row in group]
    original = [r for g in saved["cases"].values() for r in g]
    c, m, y, j, t = map(np.asarray, zip(*rebuilt, strict=True))
    for row, (_, duration, sign, place, end) in zip(original, rebuilt, strict=True):
        if (len(row["dwell"]), row["sign"], row["j"], row["t"]) != (
            duration,
            sign,
            place,
            end,
        ):
            raise ValueError("wrong timing or release")
    p, _ = probabilities(c, [[1.0, 1.0], [1.0, 0.0]])
    error = float(np.max(abs(p - np.array([[r["p"], r["skip"]] for r in original]))))
    if error > PAD or not np.isin(y, [-1, 1]).all():
        raise ArithmeticError("inconsistent calibration")
    return c, m, y, error


class Comparison:
    def __init__(self, c, m, y):
        self.c, self.m, self.y = c, m, y[:, None]
        nominal = self.chance([[1.0, 1.0]])[0][:, 0]
        if np.min(nominal) <= PAD:
            raise ValueError("vanishing denominator")
        self.numerator = float(np.log(nominal - PAD).sum())
        self.curvature = 2 * ((4 + m) * W * RATIO / 2) ** 2

    def chance(self, points):
        p, grad = probabilities(self.c, points)
        return np.where(self.y > 0, p, 1 - p), [self.y * g for g in grad]

    def bounds(self, points, radius):
        chance, gradient = self.chance(points)
        q = chance + PAD
        if q.min() <= 0:
            raise ArithmeticError("invalid outcome probability")
        value = self.numerator - np.log(q).sum(0)
        # Tangent log at a positive floor works even at a centre probability
        # near zero. Accumulate the linear term before taking absolute values.
        target = np.maximum(q, min(0.06, 2 * radius))
        cost = sum(abs((g / target).sum(0)) for g in gradient) * radius
        remainder = ((radius**2 * self.curvature[:, None]) / target).sum(0)
        top = (np.log(target) + (q - target) / target).sum(0) + cost + remainder
        return value, self.numerator - top - 1e-7

    def enclosure(self, fixed=False, limit=LIMIT):
        boxes = np.array([[1.0, 1.0]])
        half = 1.0
        low = high = np.array([1.0, 1.0])
        axes = np.array([1.0, 0.0 if fixed else 1.0])
        shifts = np.array(
            [[-1, 0], [1, 0]] if fixed else [[-1, -1], [1, -1], [-1, 1], [1, 1]]
        )
        counts = []
        for depth in range(DEPTH + 1):
            scores, bounds = np.hsplit(
                np.vstack(
                    [
                        np.column_stack(self.bounds(a, half))
                        for a in np.array_split(boxes, (len(boxes) + 127) // 128)
                    ]
                ),
                2,
            )
            if np.any(bounds > scores + 1e-7):
                raise ArithmeticError("bad enclosure")
            present = boxes[scores[:, 0] <= limit]
            if len(present):
                low = np.minimum(low, present.min(0))
                high = np.maximum(high, present.max(0))
            # Only outer coordinate bounds are requested. A box entirely
            # inside the known envelope cannot extend either projection.
            outside = np.any(
                (boxes - half * axes < low) | (boxes + half * axes > high), axis=1
            )
            remain = boxes[(bounds[:, 0] <= limit) & outside]
            counts.append([depth, len(boxes), len(remain)])
            if len(remain) == 0:
                break
            if depth == DEPTH:
                low = np.minimum(low, remain.min(0) - half * axes)
                high = np.maximum(high, remain.max(0) + half * axes)
                break
            half /= 2
            offsets = shifts * half
            boxes = (remain[:, None, :] + offsets).reshape(-1, 2)
        return np.array([low, high]).T, counts


def report(root=prepare.ROOT):
    c, m, y, error = collect(root)
    test = Comparison(c, m, y)
    limits, counts = test.enclosure()
    fixed, steps = test.enclosure(fixed=True)
    trials = [
        [1.0, 1.0],
        [0.0, 1.0],
        [1.0, 0.0],
        [0.5, 1.0],
        [1.0, 0.5],
        [np.sqrt(0.75), 1.0],
    ]
    values = test.bounds(trials, 0.0)[0]
    s = limits[0, 0]
    return dict(
        source=prepare.digest(HERE / "results.json"),
        plan=prepare.digest(HERE / "RATES_PLAN.md"),
        max_error=error,
        n=len(y),
        target=LIMIT,
        moving=limits[0].tolist(),
        stationary_remote=limits[1].tolist(),
        leg_limit=2 * sqrt(1 - s * s),
        fixed_dwell=dict(
            moving=fixed[0].tolist(),
            leg_limit=2 * sqrt(1 - fixed[0, 0] ** 2),
            counts=steps,
        ),
        counts=counts,
        comparisons=[
            dict(rates=pair, log=float(val))
            for pair, val in zip(trials, values, strict=True)
        ],
    )


if __name__ == "__main__":
    print(
        json.dumps(
            report(Path(sys.argv[1]) if len(sys.argv) > 1 else prepare.ROOT),
            indent=1,
            allow_nan=False,
        )
    )
