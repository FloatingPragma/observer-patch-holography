"""Compare a complete pair report with its odd-only version on the same release."""

from math import log

import numpy as np

from ...research.free_records.box import cli
from . import ball_duration as m

d = m.d
STEP = 0.09
# One random link per trial. End links have zero weight.
CHANCES = np.array([16 - j**2 for j in range(-4, 5)])
DRAW = CHANCES / CHANCES.sum()


def records(s, ix, a, b, value):
    # Prepare the mixture from sharp launches and coherent pairs. Keep the
    # same age and the same success flag on the sharp and odd questions.
    sharp = np.zeros((2, 10))
    odd = np.zeros(9)
    success = 0
    for prob, ray in value:
        obs = d.filtered(s, ix, a, b, ray)
        weight = prob * obs["success"]
        success += weight
        sharp += weight * np.array(obs["conditional"]["sharp"])
        odd += weight * np.array(obs["conditional"]["odd"])
    yes = np.array([sum(sharp[j % 2, j : j + 2]) for j in range(9)])
    rows = np.stack([np.full(9, 1 - success), success - yes, yes - odd, odd], axis=1)
    assert np.min(rows) > 0
    return rows


def launch(s, t):
    assert max(abs(s), abs(t)) <= 0.1
    sites = np.eye(10)
    for j, c in enumerate([s, t]):
        for sign in (1, -1):
            yield 0.1 + sign * c, (sites[j] + sign * sites[-1 - j]) / np.sqrt(2)
    for x in sites[2:-2]:
        yield 0.1, x


def read(mounted=False):
    links = d.wave.waves.wiring(mounted)
    s, ix, _ = d.wave.waves.short.alternating(links, None, d.wave.waves.PATH)
    a, b = d.wave.neutral.layers(s, ix)
    ref = records(s, ix, a, b, launch(0, 0))
    panels = []
    for x, y in [(1, 0), (0, 1), (1, -1 / 3), (51 / 71, -1)]:
        arms = [records(s, ix, a, b, launch(v * x, v * y)) for v in (STEP, -STEP)]
        np.testing.assert_allclose((arms[0] + arms[1]) / 2, ref, rtol=0, atol=2e-13)
        change = (arms[0] - arms[1]) / (2 * STEP)
        slopes = DRAW @ change
        panels.append(
            dict(
                first=x,
                second=y,
                positive=arms[0].tolist(),
                negative=arms[1].tolist(),
                duration=float(d.G * slopes[3]),
                full_entropy=float(-DRAW @ (np.log(ref) * change).sum(axis=1)),
                binary_entropy=float(log(37 / 3) * slopes[3]),
            )
        )
    return dict(
        release=d.wave.waves.step.s.RELEASE,
        manifest_sha256=d.wave.waves.step.PIN,
        archive_sha256=d.wave.waves.step.DIGEST,
        level=4,
        seed=d.wave.waves.step.s.SEED,
        holders=list(d.wave.waves.PATH),
        step=STEP,
        weights=CHANCES.tolist(),
        report=["failure", "vacant", "even", "odd"],
        reference=ref.tolist(),
        panels=panels,
        physical_ball=None,
        area=None,
        stress=None,
    )


if __name__ == "__main__":
    cli(read, __file__)
