"""Print the independent controls, raw meter readings and finite-count replays."""

import json

import numpy as np

from ..charged_ring import fusion
from . import balance, inertia, loop, occupied, recoil
from .contacts import Release, rates
from .read import motion
from .tree import OPENINGS, Tree


def source(tree):
    squares = (tree.survey()**2).sum(axis=1)
    cuts = []
    for stop in (tree.tips[0], tree.inlets[0]):
        tree.move(tree.a, stop)
        cuts.append(tree.cut(0))
        tree.move(stop, tree.a)
    s = Release(tree)
    table = rates(s)
    contrast = recoil.experiment(s, fitted=(0., 1.))
    return dict(cuts=cuts, squares=squares.tolist(), moving=table.tolist(), fit=motion(table),
                signed=recoil.read(contrast, 1e-10))


def scan(s, store, hole):
    sweep = [balance.expose(s, r, store=store, hole=hole) for r in range(11)]
    best = max(sweep, key=lambda row: row["success"])
    back = balance.expose(s, best["range"], store=store, hole=hole, reverse=True)
    return dict(store=store, hole=hole, sweep=sweep, reverse=back)


def run():
    t = Tree()
    s = Release(t, full=True)
    compact = Release(t)
    fit = motion(rates(s))
    exposed = [loop.compare(t, x) for x in range(3)]
    first = exposed[0]
    controls = [dict(), dict(lead=2, spacing=4), dict(stock=4), dict(stock=1),
                dict(split=2), dict(bias=1), dict(bias=2), dict(split=2, bias=3)]
    return dict(
        openings=[dict(collar=o.collar, left=o.left, right=o.right, amplitude=str(o.amplitude))
                  for o in OPENINGS],
        cables=[dict(settings=kw, result=source(Tree(**kw))) for kw in controls],
        clock=balance.clock(), fit=fit, stores=[occupied.weigh(s, j) for j in (0, 1)],
        turns=occupied.chart(s), packets=[occupied.exchange(s, j) for j in range(3)],
        last_join=fusion.audit(130), recoil=recoil.sample(s), current=inertia.sample(t),
        current_ports=[np.asarray(a).tolist() for a in inertia.measure(t)],
        response=exposed, loop_flags=loop.survey(loop.settings(t), 0).tolist(),
        replica=loop.sample(first["observed"], fit["speed"], first["angle"]),
        transfers=[scan(compact, j, h) for j in (0, 1) for h in (False, True)],
    )


if __name__ == "__main__":
    print(json.dumps(run(), allow_nan=False, indent=2))
