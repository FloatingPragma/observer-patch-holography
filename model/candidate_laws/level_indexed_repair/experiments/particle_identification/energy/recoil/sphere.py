"""A finite part of the complete candidate sphere, including all native flight contacts."""

from functools import cache
from pathlib import Path
import sys
import numpy as np

LAW = Path(__file__).resolve().parents[4]
sys.path[:0] = [
    str(Path(__file__).resolve().parents[2]),
    str(LAW / "observer_trials"),
    str(LAW),
]
from sphere202 import LEVEL, Opening, Settlement, peers as chart
from continuation import advance_reserved, reserve
from reacquire import books, snapshot


def label_sites():
    rng = np.random.default_rng(1)
    faces = rng.choice(20, 5, replace=False)
    fractions = rng.random(5)
    width = 4**LEVEL
    sites = []
    for face, fraction in zip(faces, fractions, strict=True):
        numerator, denominator = float(fraction).as_integer_ratio()
        sites.append(2 * (int(face) * width + numerator * width // denominator))
    return sites


LABELS = {u: 1 << i for i, u in enumerate(label_sites())}
BEA = chart(0)[1]
PROTECTED = {u // 2 for u in (0, BEA, *LABELS)}


def drain(home):
    return home % 257 == 139 and home not in PROTECTED


@cache
def priorities(station):
    return tuple(sorted((v for v in chart(station) if not drain(v // 2)), reverse=True))


def native_map(visited):
    # Preserve the reference home from the calibration chart. Its book stays
    # empty. Each acquisition verifies that no payment uses a truncated edge.
    watched = set(visited) | {272}
    homes = {u // 2 for u in watched}
    homes.update(v // 2 for u in watched for v in chart(u))
    names = sorted(homes | PROTECTED)
    indexes = {h: i for i, h in enumerate(names)}

    def local(u):
        return 2 * indexes[u // 2] + u % 2

    sink = 2 * len(names)
    near = np.full((sink + 1, 3), sink, dtype=np.int32)
    stock = np.zeros(sink + 1, dtype=np.int32)
    hand = np.zeros_like(stock)
    mask = np.zeros(sink + 1, dtype=np.uint8)
    for home in names:
        if drain(home):
            continue
        for lane in range(2):
            u = 2 * home + lane
            i = local(u)
            stock[i] = 1
            mask[i] = LABELS.get(u, 0)
            for k, v in enumerate(chart(u)):
                if v // 2 in indexes and not drain(v // 2):
                    near[i, k] = local(v)
    priority = near.copy()
    priority[priority == sink] = -1
    priority = np.sort(priority, axis=1)[:, ::-1].copy()
    return Opening(
        LEVEL,
        1,
        0,
        names,
        [local(u) for u in LABELS],
        local(BEA),
        near,
        sink,
        stock,
        hand,
        stock.astype(bool),
        mask,
        priority,
        None,
    )
