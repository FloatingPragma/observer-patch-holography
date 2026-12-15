"""Supply a round reference. Compare its response at different equal-status centres."""

from functools import cache
from pathlib import Path
import json
import numpy as np
from scipy.linalg import eigh

from . import angular_meter as meter
from . import colour_modes as cm

OUT = Path(__file__).with_suffix(".json")
LOSS = np.array([0.0, cm.SLOW, cm.FAST])


@cache
def modes():
    k, h = (np.array(x, complex)[:3, :3] for x in cm.e.group(12, "CD"))
    values, vec = eigh(-h, k + h / 3)
    np.testing.assert_allclose(values, LOSS, rtol=0, atol=1e-13)
    vec *= np.exp(-1j * np.angle(vec[np.argmax(abs(vec), axis=0), np.arange(3)]))
    return np.vstack((vec, np.zeros((2, 3))))


def launch(n, t=1.0, anchor=0):
    n = np.asarray(n)
    assert abs(n @ n - 1) < 1e-12
    vec = np.insert(n[::2] + 1j * n[1::2], anchor, t)
    a = modes() @ vec
    return a / np.linalg.norm(a)


def slope(n, t=1.0, anchor=0):
    n = np.asarray(n)
    a, b = np.delete(LOSS, anchor) - LOSS[anchor]
    return t * t * (8 * (a + b) - 10 * (a * (n[:2] @ n[:2]) + b * (n[2:] @ n[2:])))


def survey(n, anchor):
    a, b = [launch(x, anchor=anchor) for x in (n, -n)]

    def cd(x, y):
        return meter.read(x, y)[:, 2:4].sum(axis=1)

    aa, bb, ab = cd(a, a), cd(b, b), cd(a, b)
    angle = ab / np.sqrt(aa * bb)
    assert abs(angle[1]) < 1e-14
    changes = []
    for c, d in [(angle[0], -1 / 6), (angle[2], 1 / 6)]:
        change = 2 * c * (1 - d * LOSS[anchor]) / (d * (1 + c))
        value = 8 * (LOSS.sum() - 3 * LOSS[anchor]) - 10 * change
        assert abs(value - slope(n, anchor=anchor)) < 2e-12
        changes.append(float(value))
    return dict(
        n=n.tolist(),
        self_plus=aa.tolist(),
        self_minus=bb.tolist(),
        pair=ab.tolist(),
        cosine=angle.tolist(),
        scalar_slopes=changes,
    )


def report():
    # 6488 x² − 7440 x + 945 is positive at zero and negative at a fifth
    # of the root sum. Hence the larger positive root exceeds 4 times the smaller.
    assert 945 * 25 * 6488 < 4 * 7440**2
    return dict(
        scope="Supplied round angular reference. Unit anchor. Fixed launch commands. No proper ranges assumed.",
        manifest_sha256=cm.e.r.m.reg.DIGEST,
        mode_losses=LOSS.tolist(),
        GH_odd=cm.e.f.DIALS,
        reference_scalar=12,
        best_minimum_slope=float(8 * cm.SLOW - 2 * cm.FAST),
        anchors=[
            dict(
                anchor=name,
                mean_scalar_slope=float(3 * (LOSS.sum() - 3 * LOSS[i])),
                comparisons=[
                    survey(n, i)
                    for n in (np.eye(4)[0], np.eye(4)[2], np.arange(1, 5) / np.sqrt(30))
                ],
            )
            for i, name in enumerate(("quiet", "slow", "fast"))
        ],
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=2, allow_nan=False))
