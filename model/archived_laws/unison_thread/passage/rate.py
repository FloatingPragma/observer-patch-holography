"""Enclose the joint electrical gain and moving-clock scale on ordinary deliveries."""

from math import log, sqrt
import json
import numpy as np

from ...chime import ports
from ..turnaround import forecast, rates
from . import phase, read, settle

LIMIT = log(200)
HERE = settle.HERE
W = rates.W
BETA = rates.RATIO


def amplitudes(row, sequence):
    m = len(row["movement"])
    a = np.zeros((3, m + 1), complex)
    a[:, 0] = forecast.field.RESET[:3]
    b = forecast.field.RESET[3:]
    axis = np.outer(ports.N[1], ports.N[1])
    tangent = np.eye(3) - axis
    label = 0
    for name, gate, _ in sequence:
        if name == "free":
            label += 1
            if label in row["movement"]:
                if abs(a[:, -1]).max() > 1e-12:
                    raise ArithmeticError("overflow")
                a = axis @ a + tangent @ np.roll(a, 1, axis=1)
                continue
        a = gate[:3, :3] @ a
        b = gate[3:, 3:] @ b
    if label != row["t"]:
        raise ValueError("wrong exposure")
    return a[0] / np.sqrt(2), b[0] * (-1j if row["j"] % 2 else 1) / np.sqrt(2)


class Joint(rates.Comparison):
    def __init__(self, records, calibrations):
        a, b, angle, y = zip(*records, strict=True)
        self.m = np.array([len(v) - 1 for v in a])
        n = max(self.m) + 1
        self.a = np.vstack([np.pad(v, (0, n - len(v))) for v in a])
        self.b = np.array(b)[:, None]
        self.angle = np.array(angle)[:, None]
        self.y = np.array(y)[:, None]
        self.freq = -1j * W * np.arange(n)[:, None]
        self.fast = -1j * W * BETA * self.m[:, None]
        self.curvature = 2 * ((self.m * W * BETA + abs(self.angle[:, 0])) / 2) ** 2
        base = self.chance([[1.0, 1.0]])[0]
        if np.min(base) <= read.PAD or not np.isin(self.y, [-1, 1]).all():
            raise ValueError("invalid sign or probability")
        self.numerator = float(np.log(base - read.PAD).sum())
        g, se = np.array(calibrations).T
        self.precision = float(np.sum(se**-2))
        self.gain = float(np.average(g, weights=se**-2))
        self.offset = 0.5 * self.precision * (1 - self.gain) ** 2
        # Sign likelihood is at most one before numerical padding.
        self.radius = sqrt(
            2
            * (LIMIT + self.offset - self.numerator + len(y) * read.PAD + 1e-6)
            / self.precision
        )
        if self.gain - self.radius < 0 or self.gain + self.radius > 2:
            raise ValueError("outer electrical region too large")

    def chance(self, points):
        s, g = np.array(points).T
        z = np.exp(self.freq * s)
        phase_factor = np.exp(1j * self.angle * (g - 1))
        a = (self.a @ z) * phase_factor
        b = self.b * np.exp(self.fast * s)
        amp = a + b
        d_s = (self.a @ (self.freq * z)) * phase_factor + self.fast * b
        d_g = 1j * self.angle * a
        p = abs(amp) ** 2
        return np.where(self.y > 0, p, 1 - p), [
            self.y * 2 * (amp.conj() * d).real for d in (d_s, d_g)
        ]

    def bounds(self, points, radius):
        value, lower = super().bounds(points, radius)
        distance = abs(np.asarray(points)[:, 1] - self.gain)
        least = np.maximum(distance - radius, 0.0)
        return (
            value + self.precision * distance**2 / 2 - self.offset,
            lower + self.precision * least**2 / 2 - self.offset - 1e-7,
        )


def build(level):
    cases = json.loads((HERE / "phase.json").read_bytes())
    if cases["view"] != settle.digest(phase.ROOT / "hashes.json"):
        raise ValueError("wrong measurements")
    records = []
    calibrations = []
    checks = []
    for name in settle.cases(phase.ROOT, True):
        if not name.startswith(level):
            continue
        info, tape, hands = settle.read(name, phase.ROOT, True)
        g, se, angle, _ = phase.exposure(info, tape)
        rows = read.select(info, tape["lab"])
        seqs = forecast.transforms(info, tape, rows)
        first = len(records)
        for r, seq, ref in zip(rows, seqs, cases["reports"][name], strict=True):
            phi, _ = phase.angles(r, angle)
            a, b = amplitudes(r, seq)
            y = int(hands[r["t"] - 1, r["j"]])
            if (y, r["t"], r["j"], r["origin"]) != (
                ref["sign"],
                ref["t"],
                ref["j"],
                ref["origin"],
            ):
                raise ValueError("changed releases")
            records.append((a, b, phi, y))
        calibrations.append((g, se))
        checks.append((slice(first, len(records)), g, name))
    test = Joint(records, calibrations)
    for segment, g, name in checks:
        p = test.chance([[1, g], [1, 0], [1, 1]])[0][segment]
        previous = np.array(
            [[r[k] for k in ("p", "none", "nominal")] for r in cases["reports"][name]]
        )
        np.testing.assert_allclose(
            np.where(test.y[segment] > 0, p, 1 - p), previous, atol=read.PAD, rtol=0
        )
    return test


def report():
    panels = {}
    for level in ("L3", "L2"):
        test = build(level)
        limits, steps = test.enclosure(limit=LIMIT)
        fixed, _ = test.enclosure(fixed=True, limit=LIMIT)
        s = limits[0, 0]
        panels[level] = dict(
            n=len(test.m),
            gain=test.gain,
            se=1 / sqrt(test.precision),
            outer_radius=test.radius,
            moving=limits[0].tolist(),
            response=limits[1].tolist(),
            fixed=fixed[0].tolist(),
            speed_limit=sqrt(1 - s * s),
            half_at_unit=float(test.bounds([[sqrt(0.75), 1]], 0)[0][0]),
            steps=steps,
        )
    return dict(
        source=settle.digest(HERE / "phase.json"),
        plan=settle.digest(HERE / "RATE_PLAN.md"),
        limit=LIMIT,
        panels=panels,
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=1, allow_nan=False))
