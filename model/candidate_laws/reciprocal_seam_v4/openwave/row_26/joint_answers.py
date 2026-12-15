"""Complete two-name histograms at H for the uninterrupted nine-holder guide."""

from functools import cache
from math import hypot, log, sqrt
from pathlib import Path
import json

import numpy as np

from . import action_flow as flow
from . import colour_ruler as colour

OUT = Path(__file__).with_suffix(".json")
UNIT = np.eye(3)
BASE = UNIT / 3


def ray(v):
    return np.outer(v, v.conj())


def bases():
    """The first frame is computational by symmetry. Rows are kets."""
    yield UNIT
    n = np.arange(3)
    for k in range(3):
        yield np.exp((2j * np.pi / 3) * (np.outer(n, n) + k * n**2)) / sqrt(3)


def resets():
    return {
        "project": np.array([ray(v) for v in UNIT]),
        "erase": np.array([BASE] * 3),
        "next": np.array([ray(v) for v in np.roll(UNIT, -1, axis=0)]),
        "coherent": np.array([ray(v) for v in list(bases())[2]]),
    }


@cache
def first(p):
    """G after the live GI visit, subnormalized by H's earlier outcome j."""
    blocks = np.empty((3, 3, 3, 3), complex)
    for x in range(3):
        triple = flow.pass_gh(flow.pass_dg(p, 1, ray(UNIT[x])))
        pair = triple.reshape(3, 9, 3, 9).trace(axis1=0, axis2=2).reshape((3,) * 4)
        for j in range(3):
            g = pair[:, j, :, j]
            blocks[x, j] = (g + BASE * np.trace(g)) / 2
    return blocks


def reader(g, sigma, y):
    """Second DG then GH, tracing each spent colour."""
    q = np.trace(g)
    next_g = (g + q * y + 1j * (y @ g - g @ y)) / 2
    return (q * sigma + next_g + 1j * (next_g @ sigma - sigma @ next_g)) / 2


def histogram(p, returns, frame):
    """Entries are Pr(j,k|x,y) in x,y,j,k order. Keep the full answer."""
    result = np.empty((3,) * 4)
    for x, y, j in np.ndindex(3, 3, 3):
        dest = reader(first(p)[x, j], returns[j], ray(frame[y]))
        result[x, y, j] = np.diag(frame.conj() @ dest @ frame.T).real
    return result


def slopes(returns, frame):
    lo, rates, hi = [histogram(p, returns, frame) for p in (1 / 6, 1 / 3, 1 / 2)]
    derivative = 6 * (hi - lo)  # endpoints are s=1/4 and 5/12
    first_match = np.einsum("xyxk->", rates) / 9
    assert abs(first_match - 0.5) < 1e-12
    ent = -float(np.sum(derivative * np.log(rates))) / 9
    return dict(
        joint_entropy_slope=ent,
        residual=log(2) + ent,
        second_match_slope=float(np.einsum("xyjy->", derivative)) / 9,
        minimum_blank_bin=float(rates.min()),
    )


def bounds():
    spread = 2 * log(7) + log(5 / 2)
    steering = log(7 / 5) / 2
    mean = hypot(sqrt(2) * spread, 2 * log(4)) / 48
    return dict(
        first_surplus=log(2) / 2,
        steering_cost=steering,
        mean_cost=mean,
        lower=log(2) / 2 - steering - mean,
    )


def report():
    panels = {}
    for name, returns in resets().items():
        frames = [slopes(returns, frame) for frame in bases()]
        panels[name] = dict(
            aligned=frames[0],
            unbiased=frames[1:],
            mean_residual=sum(x["residual"] for x in frames) / 4,
            mean_match_slope=sum(x["second_match_slope"] for x in frames) / 4,
        )
    return dict(
        manifest_sha256=colour.reg.DIGEST,
        stations=dict(zip(colour.HOMES, colour.IDS, strict=True)),
        scope="Calculated two trits at H conditional on independent D labels and frames. Slopes per first GH odd rate s.",
        bounds=bounds(),
        trials=panels,
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=2, allow_nan=False))
