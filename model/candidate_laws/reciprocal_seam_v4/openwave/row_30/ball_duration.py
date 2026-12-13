"""A measured weighted duration using unbiased rejection on individual links."""

import numpy as np

from . import end_duration as d
from ...research.free_records.box import cli


def calibration(s, ix):
    """Weights from a 16-label register checked against sharp exchange standards."""
    weights = []
    controls = []
    for j in range(1, 10):
        k = s.edges.index(tuple(d.wave.waves.PATH[j - 1 : j + 1]))
        passed = np.arange(16) < 16 - (j - 5) ** 2
        hits = []
        for sign in (1, -1):
            x = np.zeros(10)
            x[ix[[j - 1, j]]] = np.array([1, sign]) / np.sqrt(2)
            odd = np.linalg.norm(x - x[s.swaps[k]]) ** 2 / 4
            hits.append(float(np.mean(passed * odd)))
        weights.append(hits[1] - hits[0])
        controls.append(hits)
    return np.array(weights), controls


def read(mounted=False):
    links = d.wave.waves.wiring(mounted)
    s, ix, _ = d.wave.waves.short.alternating(links, None, d.wave.waves.PATH)
    a, b = d.wave.neutral.layers(s, ix)
    weights, controls = calibration(s, ix)
    x, y = np.eye(10)[[0, -1]]

    def observe(v):
        raw = d.filtered(s, ix, a, b, v)
        success = raw["success"]
        signs = success * np.array(raw["conditional"]["odd"])
        arrivals = weights * signs
        return dict(
            success=success,
            odd_per_attempt=signs.tolist(),
            accepted_per_attempt=arrivals.tolist(),
            total=float(d.G * sum(signs)),
            affine=float(d.G * (np.arange(9) / 8) @ signs),
            weighted=float(d.G * sum(arrivals)),
        )

    plus, minus = [observe((x + sign * y) / np.sqrt(2)) for sign in (1, -1)]
    mark = np.mean([observe(v)["odd_per_attempt"] for v in (x, y)], axis=0)
    delta = np.subtract(plus["odd_per_attempt"], minus["odd_per_attempt"])
    return dict(
        release=d.wave.waves.step.s.RELEASE,
        manifest_sha256=d.wave.waves.step.PIN,
        archive_sha256=d.wave.waves.step.DIGEST,
        holders=list(d.wave.waves.PATH),
        delay_draws=d.DRAWS,
        delay_choices=d.DELAY,
        even_odd_control=controls,
        plus=plus,
        minus=minus,
        marked_odd_per_attempt=mark.tolist(),
        weighted_marked=float(d.G * weights @ mark),
        duration_difference_per_link=(d.G * delta).tolist(),
        weighted_difference=plus["weighted"] - minus["weighted"],
        proper_radius=None,
        stress=None,
    )


if __name__ == "__main__":
    cli(read, __file__)
