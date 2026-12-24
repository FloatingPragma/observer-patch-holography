"""Compare oriented electric reports around the same moving vacancy."""

import json
from pathlib import Path
import sys

import numpy as np
from scipy.stats import chi2

from .. import listen
from ...matter import tracks
from . import rank

HERE = rank.HERE


def vacancy(info):
    paths, _ = tracks.follow(info)
    eligible = [p for p in paths if p["sign"] == -1 and [201, 494] in tracks.cuts(p)]
    (p,) = eligible
    route = np.asarray([x for x in tracks.cuts(p) if x[0] > 201])
    if not np.array_equal(route[:, 0], np.arange(202, 317)):
        raise ValueError("charge track lost")
    return route[:, 0] - 1, route[:, 1]


def mark(info, t, h):
    slots, side = listen.balance.endpoints(info)
    q = (
        listen.records.sphere._codes(info).reshape(1280, -1, 3)[h, t, -1].astype(int)
        // 3
        % 3
        - 1
    )
    if np.any(q == 0):
        raise ValueError("vacant instrument")
    return slots[h], side[h], q - np.asarray(info["initial_loads"])[h] + 1


def contrast(data, direction, scale, blank=False):
    norm = float(np.linalg.norm(direction.ravel()))
    scalar = float(np.sum(data * direction) / norm)
    err = np.sqrt(3 * scale)
    return dict(
        expected=0.0 if blank else norm / err,
        z=scalar / err,
        projected=scalar,
        se=err,
        minimum_norm=max(0, abs(scalar) - 5 * err),
        components=data.size,
    )


def check(pilot, held, repeat, q):
    def transverse(x):
        return x - x.mean(axis=-1, keepdims=True)

    def aggregate(x):
        return x[0] - (x[1] + x[2]) / 2

    def short(x):
        return x[0] - x[1]

    d = transverse(aggregate(pilot))
    e = transverse(short(pilot))
    total = short(held) + short(repeat)
    values = ((held.sum(2) - q[None, :]) / 3) ** 2
    stats = values.sum(1)
    tests = 2 * np.minimum(chi2.cdf(stats, len(q)), chi2.sf(stats, len(q)))
    return dict(
        count=len(q),
        gauss=tests.tolist(),
        main=contrast(aggregate(held), d, 1.5),
        blank=contrast(held[2] - held[3], d, 2, blank=True),
        first=contrast(short(held), e, 2),
        other=contrast(short(repeat), e, 2),
        combined=contrast(total / 2, e, 1),
    )


def run(pilots, fresh, repeat):
    info, pilot, held, _ = rank.load(pilots, fresh)
    sources, meters, _ = listen.unpack(pilots / "settlements", repeat)
    old = [meters["new" + a]["close"] for a in ("000", "100")]
    t, h = vacancy(info)
    pin = json.loads((pilots / "bypass/manifest.json").read_bytes())["arms"]["100"]
    third, _, _ = listen.receive(pilots / "bypass", "100", pin)
    for source in [sources["100"], third]:
        other = vacancy(source)
        np.testing.assert_array_equal(other, (t, h))
    _, independent = listen.balance.design(info)
    n = np.asarray(independent)
    words = listen.records.sphere._codes(info).reshape(1280, -1, 3)
    tt, hh = np.nonzero(words[n, 201:, -1].T // 3 % 3 != 1)

    def extract(t, h):
        slots, side, q = mark(info, t, h)

        def columns(rows):
            return np.stack([w[t[:, None], slots] * side for w in rows])

        return columns(pilot), columns(held), columns(old), q

    x = extract(t, h)
    np.savez_compressed(
        HERE / "shell.npz", t=t + 1, h=h, pilot=x[0], held=x[1], repeat=x[2], q=x[3]
    )
    y = extract(tt + 201, n[hh])
    np.savez_compressed(
        HERE / "other.npz",
        t=tt + 202,
        h=n[hh],
        pilot=y[0],
        held=y[1],
        repeat=y[2],
        q=y[3],
    )

    def j_only(a, mask):
        return check(*(v[:, mask] for v in a[:3]), a[-1][mask])

    return dict(
        track=check(*x),
        charges=check(*y),
        track_change=j_only(x, x[3] != 0),
        charges_change=j_only(y, y[3] != 0),
        charges_no_change=j_only(y, y[3] == 0),
    )


if __name__ == "__main__":
    result = run(*map(Path, sys.argv[1:]))
    (HERE / "shell.json").write_text(json.dumps(result, indent=1) + "\n")
    for k, v in result.items():
        print(
            k,
            v["count"],
            v["gauss"],
            [
                (name, round(item["z"], 3), round(item["expected"], 3))
                for name, item in v.items()
                if isinstance(item, dict)
            ],
        )
