"""Retrospective joint radius on the 157 series and on both series."""

from dataclasses import dataclass
import json
from math import log
from pathlib import Path

import numpy as np

from ..compass import archive
from ..passage import phase, read, settle
from ..radial import project
from ..turnaround import forecast
from . import verify

HERE = Path(__file__).parent
PAD, LIMIT = 1e-7, log(200)
CASES = ("unit_vs_meter", "meter_vs_meter", "unit_vs_unit")


@dataclass
class Panel:
    power: np.ndarray
    weights: np.ndarray
    base: np.ndarray
    contrast: np.ndarray
    gain: np.ndarray
    total: dict

    def bounds(self, left, right, case):
        """Enclose scores with a derivative interval away from the centre."""
        ref, shell = case.split("_vs_")
        c = self.weights if shell == "unit" else self.weights * self.gain[:, None]
        k = self.power[:, None]
        mid = (left + right) / 2
        theta = c @ (mid**k)
        radius = np.zeros_like(theta)
        zero = left == 0
        if zero.any():
            radius[:, zero] = abs(c) @ (right[zero] ** k - left[zero] ** k)
        if (~zero).any():
            a, b = left[~zero], right[~zero]
            x, y = k * a ** (k - 1), k * b ** (k - 1)
            upper = abs(c @ (x + y)) + abs(c) @ abs(y - x)
            radius[:, ~zero] = upper * (b - a) / 4
        amp = self.contrast[:, None] * np.exp(1j * theta)
        p = self.base[:, None] + amp.real
        # Taylor in angle, bounded second derivative, and the trivial amplitude bound.
        err = np.minimum(
            2 * abs(amp), abs(amp.imag) * radius + abs(amp) * radius**2 / 2
        )
        num = self.total[ref]
        low = num - np.log(np.minimum(1, p + err) + PAD).sum(0)
        high = num - np.log(np.maximum(0, p - err) + PAD).sum(0)
        return low, high


def measure(keys, root, booking, frame, mesh):
    weights, gain, signs, readings = [], [], [], []
    nu = frame[6]
    for key in keys:
        info, tape, answers = settle.read(key, root, booking)
        if (info["faces"], info["neighbors"]) != mesh:
            raise ValueError("unexpected mesh")
        rows = read.select(info, tape["lab"])
        w = verify.edge_sum(info, tape, rows, frame)
        g, _, ref, _ = phase.exposure(info, tape)
        np.testing.assert_allclose(
            w.sum(1), [phase.angles(r, ref)[0] for r in rows], atol=1e-9, rtol=0
        )
        weights.append(w)
        gain.extend([g] * len(rows))
        seen = set()
        for row, seq in zip(rows, forecast.transforms(info, tape, rows), strict=True):
            p = phase.hand(seq, row["j"])
            readings.append([p(0), p(np.pi / 2), p(np.pi)])
            event = (row["t"] - 1, row["j"])
            y = int(answers[event])
            if event in seen or abs(y) != 1:
                raise ValueError("repeated or absent answer")
            seen.add(event)
            signs.append(y)
    w = np.concatenate(weights)
    gain = np.asarray(gain)
    y = np.asarray(signs)
    p, q, r = np.array(readings).T
    base = 0.5 + y * ((p + r) / 2 - 0.5)
    z = y * ((p - r) / 2 + 1j * ((p + r) / 2 - q)) * np.exp(-1j * w.sum(1))
    total = {}
    for k, g in (("unit", 1), ("meter", gain)):
        prob = base + (z * np.exp(1j * w.sum(1) * g)).real
        if not np.all(prob > PAD):
            raise ArithmeticError("unresolved numerator")
        total[k] = float(np.log(prob - PAD).sum())
    return Panel(nu - 1, w * (nu + 1) / 2, base, z, gain, total)


def merge(intervals):
    out = []
    for left, right in sorted(intervals):
        if out and out[-1][1] == left:
            out[-1][1] = float(right)
        else:
            out.append([float(left), float(right)])
    return out


def enclose(panels, case):
    def bounds(a, b):
        return np.sum([p.bounds(a, b, case) for p in panels], axis=0)

    a, b = np.array([0.0]), np.array([1.0])
    covered, uncertain = [], []
    minimum = best = np.inf
    for depth in range(18):
        lo, hi = bounds(a, b)
        lo -= PAD
        hi += PAD
        if not np.all(lo <= hi):
            raise ArithmeticError("broken bound")
        inside = hi <= LIMIT
        covered.extend(zip(a[inside], b[inside]))
        best = min(best, hi.min())
        unclear = (lo <= LIMIT) & ~inside
        # If no survivor is established, also narrow the minimum score bracket.
        split = unclear | ((best > LIMIT) & (lo < best - 0.02))
        if depth == 17:
            uncertain.extend(zip(a[unclear], b[unclear]))
            split[:] = False
        minimum = min(minimum, np.min(lo[~split], initial=np.inf))
        if not split.any():
            break
        x, y = a[split], b[split]
        z = (x + y) / 2
        a, b = np.r_[x, z], np.r_[z, y]
    s = np.array([0.84, 0.871])
    values = bounds(s, s)[0]
    return dict(
        inside=merge(covered),
        possible=merge(covered + uncertain),
        global_lower=float(minimum),
        minimum_upper=float(best),
        at_084=float(values[0]),
        at_0871=float(values[1]),
    )


def report():
    data = {}
    for level in ("L3", "L2"):
        for series, root, book in (
            ("157", archive.ROOT, archive.BOOK),
            ("156", phase.ROOT, True),
        ):
            keys = [k for k in settle.cases(root, book) if k.startswith(level)]
            if series == "157":
                info, _ = archive.inputs(keys[0])
                frame = project.frame(info, check=True)
                mesh = (info["faces"], info["neighbors"])
            data[series + level] = measure(keys, root, book, frame, mesh)

    def group(panels):
        return dict(
            n=sum(len(x.base) for x in panels),
            **{case: enclose(panels, case) for case in CASES},
        )

    return dict(
        archives=[settle.digest(x / "hashes.json") for x in (archive.ROOT, phase.ROOT)],
        threshold=LIMIT,
        pad=PAD,
        fresh=group([v for k, v in data.items() if k.startswith("157")]),
        combined=group(list(data.values())),
        panels={k: group([v]) for k, v in data.items()},
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=1, allow_nan=False))
