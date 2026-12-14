"""Replay both order comparisons and the controls on their declared instruments."""

import json

import numpy as np

from ..internal_charge.tree import SITES, Tree
from . import banks, echo, impulse, local, meter, predict, probe, speed, work
from .guide import Guide


def source():
    rows = []
    for stock in (1, 4, 5):
        for wait in (0, 1, 2):
            s = Guide(Tree(stock=stock), wait=wait)
            joint = probe.ports(s.pair)
            rows.append(dict(stock=stock, wait=wait, flags=probe.signs(s.pair).tolist(),
                             quadrature=joint.tolist(),
                             independent=np.outer(joint.sum(axis=1), joint.sum(axis=0)).tolist()))
    return rows


def path():
    s = probe.Sector([(0, 16), (16, 12)], {0: 5, 16: 1, 12: 1}, [-2, -1])
    return dict(words=s.words, v4=(abs(s.evolve(4))**2).tolist(),
                reversed=(abs(echo.release(s, 4)[:, 0])**2).tolist(),
                fixed=(abs(echo.release(s, 4, echo=False)[:, 0])**2).tolist())


def replay(signed):
    tree = Tree(spacing=7)
    s = Guide(tree, signed=signed)
    full = Guide(tree, full=True, signed=signed)
    sweeps = {k: meter.Contact(s, hole=k == "hole").scan() for k in ("extra", "hole")}
    _, packets = banks.occupied(full)
    return dict(
        contact=banks.survey(s), bills=banks.weigh(full), turns=banks.turns(full),
        packets=banks.exchange(full), local_excess=banks.spread(s),
        spot=float(np.linalg.norm(packets.reshape(2, SITES, 10, 2)[:, 0, :, 0])**2),
        local=local.sample(s), impulse=impulse.sample(tree, signed=signed),
        sweep=sweeps, meter=work.sample(sweeps), withheld=predict.compare(tree, signed=signed),
    )


def run():
    return dict(source=source(), path=path(), comparison=speed.sample(),
                signed=replay(True), loss=replay(False))


if __name__ == "__main__":
    print(json.dumps(run(), allow_nan=False, indent=2))
