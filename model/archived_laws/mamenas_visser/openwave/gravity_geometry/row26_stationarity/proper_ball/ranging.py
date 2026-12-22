"""Committed tag comparisons, native first-return routes and a source-alone control."""

import argparse
from collections import deque

import numpy as np

from acquire import (
    ACTIVE,
    DESIGN,
    EDGES,
    EXPOSED,
    FEATURES,
    HERE,
    VISIBLE,
    check_sources,
    compare_or_write,
    distribution,
    native_banks,
    setting,
)


def path(target):
    queue = deque([[0]])
    while queue:
        route = queue.popleft()
        if route[-1] == target:
            return route
        candidates = sorted(
            {i for edge in EDGES if route[-1] in edge for i in edge} - set(route)
        )
        queue.extend(route + [i] for i in candidates)
    raise ValueError(target)


def rounded_word_reads(rng, sources, n):
    _, rates, _ = native_banks()
    output = []
    for name, t in sources:
        p = distribution(setting(name, t), FEATURES)
        full = rng.choice(4096, n, p=p)
        table = []
        for i, j in EXPOSED:
            zi, zj = (full >> i) & 1, (full >> j) & 1
            pairs = 2 * zi + zj
            # Actual two-sector branch read of the immutable material.
            active = np.empty(n, dtype=int)
            for same in (False, True):
                use = (zi == zj) == same
                complete = rng.multinomial(4096, rates[same], size=int(sum(use)))
                active[use] = complete[:, list(ACTIVE)].sum(axis=1)
            table.append(dict(branch=pairs.tolist(), active=active.tolist()))
        output.append(dict(arm=name, t=t, exposures_per_seam=4096, edges=table))
    return output


def due_route(rng, route, count):
    # No replacement of the source/endpoint labels between fresh attempts.
    full = rng.integers(0, 4096, count)
    elapsed = np.zeros(count, dtype=int)
    ticks = np.zeros(count, dtype=int)
    statistics = []
    for left, right in zip(route[:-1], route[1:], strict=True):
        same = ((full >> left) & 1) == ((full >> right) & 1)
        cross = np.where(same, 1 / 3, 1 / 2)
        live = np.arange(count)
        intervals = []
        while live.size:
            a = rng.random(live.size) < 1 / 3
            b = rng.random(live.size) < 1 / 3
            x = rng.random(live.size) < cross[live]
            raw = 4 * a.astype("int8") + 2 * b + x
            hour = rng.random(live.size) < 0.5
            ticks[live] += hour
            elapsed[live] += 1
            intervals.append(
                dict(
                    offered=live.size,
                    signs=np.bincount(raw, minlength=8).tolist(),
                    ticks=int(hour.sum()),
                )
            )
            live = live[~(x & ~(a & b))]
        statistics.append(intervals)
    return dict(
        route=route,
        n=count,
        offers=np.bincount(elapsed).tolist(),
        ticks=np.bincount(ticks).tolist(),
        leg_records=statistics,
    )


def source_control(rng, n):
    """Common noise for an independent sham and isolated fixed-purity change."""
    enrolled = rng.integers(0, 4096, n)
    counts = []
    for age in range(4):
        records = []
        for e in EDGES:
            i, j = e
            same = ((enrolled >> i) & 1) == ((enrolled >> j) & 1)
            cross = np.where(same, 1 / 3, 1 / 2)
            # The mixed neighbor P_z/3 is invariant under every native
            # gate. The sharp register remains pure in its committed triplet.
            # These statements determine all subsequent sign probabilities.
            u, v, w = rng.random((3, n))
            common = w < cross
            a, b = u < 1 / 3, v < 1 / 3
            a1 = u < (0 if i == 0 else 1 / 3)
            b1 = v < (0 if j == 0 else 1 / 3)
            sham = 4 * a.astype(int) + 2 * b + common
            launch = 4 * a1.astype(int) + 2 * b1 + common
            records.append(np.bincount(8 * sham + launch, minlength=64).tolist())
        counts.append(records)
    return dict(n=n, sweeps=4, counts=counts)


def collect():
    check_sources()
    receivers = rounded_word_reads(
        np.random.default_rng(261130),
        [("ordinary", 0), ("parity", -1 / 32), ("parity", 1 / 32), ("hidden", 1 / 32)],
        1024,
    )
    routes = [path(i) for i in (1, 2, 3)]
    assert [len(r) - 1 for r in routes] == [1, 2, 3]
    route_records = [
        due_route(np.random.default_rng(seed), route, 2**20)
        for seed, route in zip((261131, 261132, 261133), routes, strict=True)
    ]
    control = source_control(np.random.default_rng(261134), 2**14)
    return dict(
        design=DESIGN,
        seeds=list(range(261130, 261135)),
        exposed=EXPOSED,
        visible=VISIBLE,
        edges=EDGES,
        word_reads=receivers,
        routes=route_records,
        source_control=control,
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--write", action="store_true")
    result = collect()
    compare_or_write(HERE / "ranging.json.gz", result, cli.parse_args().write)
    print("Observed routes", [(r["route"], r["n"]) for r in result["routes"]])
