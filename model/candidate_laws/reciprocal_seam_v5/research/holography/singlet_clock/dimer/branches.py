"""Change the available contacts and reference links separately, preserving each source."""

from dataclasses import asdict

import numpy as np

from .. import records, replay
from . import dates, guides, observe, trees

SOURCES = ("alternating", "deposited", "zero", "removed")


def questions(tree):
    n = len(tree.homes)
    k = len(tree.path.homes)
    x, y = guides.placements(n)
    foot = tree.foot
    far = foot >= (8 if k == 18 else 48)
    close = abs(foot[x]-foot[y])+(x >= k).astype(int)+(y >= k).astype(int) <= 3
    return dict(charge=far[x], vacancy=far[y], close=close, together=close & far[x] & far[y],
                line=close & far[x] & far[y] & (x < k) & (y < k))


def schedules(tree):
    path = tree.line()
    yield "line", path, path.groups
    yield "wait", path, path.groups+((),)*(len(tree.groups)-len(path.groups))
    yield "sides", tree, tree.groups


def series(tree, period):
    stops = (5, 11) if tree.path.level == 202 else (30, 60)
    old = len(tree.path.groups)
    return sorted({m*t for t in stops for m in (old, period)})


def neutral(rng, tree, groups):
    """Marked vacancy at zero, no charge and zero fields. Read by load alone."""
    n = len(tree.homes)
    v = np.eye(n, dtype=complex)[:, 0]
    gate = guides.columns()
    exchange = np.column_stack((gate[0, 0, 4], gate[0, 4, 0][::-1]))
    far = tree.foot >= (8 if tree.path.level == 202 else 48)
    stops = series(tree, len(groups))
    for t in range(1, max(stops)+1):
        for k in groups[(t-1) % len(groups)]:
            i, j = tree.parents[k], k+1
            v[[i, j]] = exchange @ v[[i, j]]
        if t in stops:
            yield observe.yes(rng, far @ (abs(v)**2))


def runs(rng, tree, groups, source, launch):
    model = tree.release(source)
    gates = [model.layer(g) for g in groups]
    stops = series(tree, len(groups))
    masks = questions(tree)
    v = launch
    for t in range(1, max(stops)+1):
        v = gates[(t-1) % len(groups)] @ v
        if t in stops:
            p = abs(v)**2
            assert np.max(abs(p.sum(axis=0)-1)) < 1e-8
            yield {name: [observe.yes(rng, z) for z in mask @ p] for name, mask in masks.items()}


def simulate():
    rng = np.random.default_rng(907159)
    results = []
    for tree in trees.trees():
        settings = []
        for name, guide, groups in schedules(tree):
            v = trees.launch(guide)
            settings.append(dict(name=name, period=len(groups), counts=series(guide, len(groups)),
                                 neutral=list(neutral(rng, guide, groups)),
                                 reports={k: list(runs(rng, guide, groups, k, v)) for k in SOURCES}))
        results.append(dict(tree=asdict(tree), settings=settings))
    return dict(collider=replay.VERSION, copies=dates.COPIES, manifest=guides.route.lens.stream.PIN,
                sphere=guides.velocity.spheres.PINS["levels"]["4"], runs=results)


if __name__ == "__main__":
    records.save("dimer/branches.json", simulate())
