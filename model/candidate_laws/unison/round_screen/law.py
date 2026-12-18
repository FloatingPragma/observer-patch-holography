"""One extra local comparison in each position half step. No modal computation."""

import json
from pathlib import Path

import numpy as np

from .. import candidate, versions
from .geometry import chart

H = 1 / 3
S = H
PULSE = 2**18
ROOT = Path(__file__).parent / "records"
RUNS = [(0, 1801), (1, 1802), (2, 1803), (3, 1804), (3, 2804), (3, 3804)]


class Arc:
    def __init__(self, launches=(), *, gap=1.0):
        # Each launch is (active version, corner of the screen, signed momentum).
        self.launches = tuple(launches)
        self.gap = gap

    def open(self, log, edges):
        surface = chart(log["faces"])
        if not np.array_equal(surface.edges, edges):
            raise ValueError("inconsistent sides")
        self.pin = self.gap * np.sqrt(1.5) / (2 * surface.radius)
        self.rng = np.random.default_rng([log["seed"], 4121])
        self.home = log["faces"][0][0]
        return surface.area, np.sqrt(surface.weight), S

    def commit_rate(self, rate):
        """No further service in the fixed-launch preparation."""

    def kick(self, x, p, count, first):
        pos = self.pin * x
        read = pos + self.rng.normal(size=len(x)) / np.sqrt(S)
        p += self.pin * (-H * pos / 2 + np.sqrt(S / 4) * self.rng.normal(size=len(x)))
        impulse = np.zeros_like(x)
        if first:
            for when, site, value in self.launches:
                if count == when:
                    impulse[self.home if site is None else site] += value
            p += impulse
        return read, impulse


def acquire(level, seed, launches, folder, *, gap=1.0):
    log, tape, book = candidate.simulate(level, seed, meter=Arc(launches, gap=gap))
    versions.audit(log, tape, book)
    folder.mkdir(parents=True, exist_ok=True)
    (folder / "home.json").write_text(
        json.dumps(log, sort_keys=True, separators=(",", ":")) + "\n"
    )
    for f, columns in (("pass.npz", tape), ("versions.npz", book)):
        np.savez_compressed(folder / f, **columns)
    print(seed, log["passes"], log["strict_repairs"], book["seal"][0], flush=True)


if __name__ == "__main__":
    for level, seed in RUNS:
        acquire(level, seed, [(1, None, PULSE)] if level == 3 else [], ROOT / str(seed))
