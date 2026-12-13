"""Read the conserved neutral sector before the two terminal layout questions."""

import numpy as np

from . import companion_shift as neutral, escape_price as a


def projectors():
    uniform = np.ones((6, 6)) / 6
    odd = (np.eye(6) - np.eye(6)[::-1]) / 2
    return {"1": uniform, "1/3": odd, "0": np.eye(6) - uniform - odd}


def resolve(groups, v, mask, colour):
    # Work on all neutral orders of each accepted charge layout, then restrict.
    rows = groups[mask[groups].any(axis=1)]
    target = mask[rows]
    x = colour @ v[rows]
    parts = {k: (p @ x)[target] for k, p in projectors().items()}
    np.testing.assert_allclose(sum(parts.values()), x[target], atol=1e-14, rtol=0)
    parts["unread"] = np.concatenate(list(parts.values()))
    return parts


def read(mounted=False):
    for chart, t, data, v, split, compact, d, s in a.flight(mounted):
        if t != 20:
            continue
        groups = neutral.sectors(data)
        assert sorted(split[groups].sum(axis=1))[-17:] == [0] + [1] * 16
        assert sorted(compact[groups].sum(axis=1))[-5:] == [0] + [6] * 4
        f = resolve(groups, v, split, d)
        h = resolve(groups, v, compact, s)
        rows = {
            key: dict(split=a.readings(f[key], 5), compact=a.readings(h[key], 5))
            for key in f
        }
    return dict(
        manifest=a.e.m.source(mounted)[0]["manifest_sha256"],
        **chart,
        count=20,
        unit=a.UNIT,
        budget=a.BUDGET,
        trials=rows,
    )


if __name__ == "__main__":
    a.e.cli(read, __file__, verify=a.verify)
