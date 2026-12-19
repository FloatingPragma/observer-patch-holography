"""Measure the matched fraction with the entire inside decision disclosed for scoring."""

import json
from concurrent.futures import ProcessPoolExecutor

import numpy as np

from . import read, match, ball


def one(job):
    pin, info, tape = read.source.extract(job)
    context, outer, inner, key, _ = read.packet(info, tape)
    by_detector = {}
    for name, data in (
        ("contrast", outer - inner),
        ("outside", outer),
        ("blank", outer + inner),
    ):
        g, word = read.observe(context, data)
        _, table = match.panel(g, key.astype(int), word)
        hit = table.sum(3) * ball.MISMATCH + table.sum(2) * (4 - ball.MISMATCH)
        numbers = table.sum((2, 3))
        # Keep the magnitude, but discard the order, for the swap control.
        distance = abs(ball.MISMATCH[:, None] - ball.MISMATCH[None, :])
        samples = np.stack([table[:, :, distance == i].sum(-1) for i in range(5)])
        by_detector[name] = np.concatenate((np.stack((numbers, hit.sum(-1))), samples))
    return job[1], pin, by_detector


def score(table, c):
    numbers, hits = table[:2]
    distances = table[2:]
    groups = []
    for g in (1, 2):
        p = 4**g / (1 + 4**g)
        cond = read.conditional(g, c)
        group = ball.MISMATCH[:, None] == np.arange(5)
        raw = cond @ group
        base = np.array([1 - p, p]) @ raw
        null = base[:, None] * base[None, :]
        change = (np.arange(5)[:, None] - np.arange(5)[None, :]) / 8
        var0 = np.sum(null * change**2)
        for x in (0, 1):
            n = int(numbers[g, x])
            measured = hits[g, x] / 8
            alt = raw[x, :, None] * base[None, :]
            slope = c * g * (x - p) / 8
            np.testing.assert_allclose(np.sum(alt * change), slope, atol=1e-14, rtol=0)
            variance = np.sum(alt * (change - slope) ** 2)
            t = slope / var0
            log = t * (measured - 0.5 * n) - n * np.log(
                np.sum(null * np.exp(t * change))
            )
            # For a mean-one-half null on [0,1] without a variance assumption.
            robust = 4 * slope * (measured - 0.5 * n) - 2 * n * slope**2
            freq = distances[:, g, x]
            assert freq.sum() == n
            swap = t * (measured - 0.5 * n) - freq @ np.log(
                np.cosh(t * np.arange(5) / 8)
            )
            groups.append(
                dict(
                    g=g,
                    route=x,
                    n=n,
                    hits=int(hits[g, x]),
                    target=0.5 + slope,
                    variance=float(variance),
                    log=float(log),
                    swap=float(swap),
                    distances=freq.tolist(),
                    bounded=float(robust),
                )
            )
    return dict(
        groups=groups,
        **{k: sum(z[k] for z in groups) for k in ("log", "bounded", "swap", "n")},
    )


def summary(data):
    return {k: score(t, 1.0 if k == "contrast" else read.C) for k, t in data.items()}


def run(data, extra, large):
    prior = json.loads((read.HERE / "match.json").read_bytes())
    seen, pins = {}, {}
    with ProcessPoolExecutor(max_workers=3) as pool:
        for name, pin, item in pool.map(one, read.source.jobs(data, extra, large)):
            if name in seen:
                raise ValueError("duplicate settlement")
            if pin is not None:
                pins[name] = (pin, None)
            seen[name] = item
            for label, table in item.items():
                n, hits = table[:2]
                old = prior["cases"][name][label]["paired"]
                assert n.sum() == old["n"] and hits.sum() == np.sum(old["hits_by_word"])
            print(name, n.sum(), flush=True)
    read.source.replication.combine(pins, lambda z: len(z))
    if seen.keys() != prior["cases"].keys():
        raise ValueError("missing settlement")
    out = {name: summary(item) for name, item in seen.items()}
    for level in ("L2", "L3"):
        rows = [v for k, v in seen.items() if k.startswith(level)]
        out[level] = summary({label: sum(t[label] for t in rows) for label in rows[0]})
    return out


if __name__ == "__main__":
    result = run(**vars(read.source.parser().parse_args()))
    (read.HERE / "forecast.json").write_text(
        json.dumps(result, indent=1, allow_nan=False) + "\n"
    )
