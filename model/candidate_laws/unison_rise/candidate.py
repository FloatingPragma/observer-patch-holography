"""Unison Rise, sampling a local transition during an Arc repair."""

from pathlib import Path
import json
import math

import numpy as np
from ..unison import candidate as unison, versions
from ..unison.round_screen import geometry, law, radar, series
from . import probe, roll

ROOT = Path(__file__).parent / "records"
MU = 5
BIAS = 4
COPIES = 256
STARTS = {
    "rise": (1.25, -0.75),
    "positive": (1.25, -25 / 32),
    "turn": (1.0, 0.0),
    "outward": (1.0, 0.125),
    "negative": (1.5, -1.5),
    "equilibrium": (3 ** (-0.25), 0.0),
    "frozen": (1.0, 0.0),
    "detuned": (1.25, -0.75),
}
# name, seed, delay before release, preparation, independent trial stream
RUNS = [(name, 25501, 0, name, i + 1) for i, name in enumerate(STARTS)] + [
    ("early", 4804, 96, "rise", 9),
    ("late", 4804, 158, "rise", 10),
    ("quiet", 25501, 0, "vacuum", 11),
    ("vacuum", 25501, 0, "vacuum", 12),
    ("horizon", 4804, 158, "vacuum", 13),
]

STARTS["vacuum"] = (math.sqrt(5 / 3), -2 * math.sqrt(5 / 3) / 3)


def expectations(phase, bias_angle):
    """X and Y from +X, X and Z from +Z under the two rotations."""
    length = math.hypot(phase, bias_angle)
    turn = 2 * (math.sin(length / 2) / length) ** 2 if length else 0.5
    return np.array(
        [
            math.cos(phase),
            math.sin(phase),
            turn * phase * bias_angle,
            1 - turn * bias_angle**2,
        ]
    )


class Transition:
    width = 1 + 4 + 3 * probe.WIDTH

    def __init__(self, delay, start, stream):
        self.delay = delay
        self.start = start
        self.stream = stream
        self.q, self.p = STARTS[start]

    def open(self, log):
        self.rng = np.random.default_rng([log["seed"], 1729, self.stream])
        self.faces = np.array(log["faces"])
        surface = geometry.chart(self.faces)
        self.du = math.sqrt(1.5) / (3 * surface.radius)
        self.probe = probe.Probe(surface)

    def measure(self, n):
        # The identical release and local homogeneous update let us evaluate
        # the scalar once. No phase or reference value is a journal column.
        age = n - self.delay
        rows = np.zeros((len(self.faces), self.width), dtype="<i4")
        if age < 1:
            return 0.0, rows
        if self.start == "frozen":
            integral = self.du
        else:
            self.q, self.p, integral, halt = roll.step(self.q, self.p, self.du)
            if halt:
                rows[:, 0] = -1
                return 0.0, rows
        angle = MU * integral
        actual_bias = BIAS * (1.125 if self.start == "detuned" else 1)
        probs = (1 + expectations(angle, MU * actual_bias * self.du)) / 2
        rows[:, 0] = 1
        rows[:, 1:5] = self.rng.binomial(COPIES, probs, (len(rows), 4))
        waves = self.probe.step(age, integral / self.du)
        rows[:, 5:14] = waves[self.faces].reshape(len(rows), -1)
        return angle, rows


class ShortSeries(series.Series):
    def open(self, log, edges):
        self.b, self.c = log["faces"][radar.B][:2]
        a, d = log["faces"][0][1:]
        self.launches = ((1, None, law.PULSE),)
        for age in (9, 13, 17, 21, 25):
            self.launches += ((age + 1, a, radar.OUT), (age + 1, d, -radar.OUT))
        return law.Arc.open(self, log, edges)


def simulate(seed, delay, start, stream, *, quiet=False):
    lab = Transition(delay, start, stream)
    meter = ShortSeries() if not delay else series.Series()
    if quiet:
        meter = law.Arc()
    log, tape, book = unison.simulate(3, seed, meter=meter, lab=lab)
    versions.audit(log, tape, book)
    return log, tape, book


def acquire(runs=RUNS):
    for name, *cfg in runs:
        log, tape, book = simulate(*cfg, quiet=name == "quiet")
        folder = ROOT / name
        folder.mkdir(exist_ok=True, parents=True)
        (folder / "home.json").write_text(
            json.dumps(log, sort_keys=True, separators=(",", ":")) + "\n"
        )
        # Matched controls of the same allocation share exactly the field tape.
        field = {k: v for k, v in tape.items() if k != "lab"}
        base = ROOT / ("early" if cfg[1] else "rise") / "field.npz"
        if name == "quiet":
            base = folder / "field.npz"
        if name in ("early", "rise", "quiet"):
            np.savez_compressed(base, **field)
        else:
            with np.load(base, allow_pickle=False) as known:
                for k, v in field.items():
                    np.testing.assert_array_equal(v, known[k])
        np.savez_compressed(folder / "lab.npz", lab=tape["lab"], **book)
        print(
            name,
            log["passes"],
            int(np.sum(tape["lab"][:, 0, 0] == 1)),
            book["seal"][0],
            flush=True,
        )


if __name__ == "__main__":
    acquire()
