"""Coherent second sweep with a single upper removed from one of three repairs."""

import argparse
import json
from pathlib import Path
import numpy as np
from scipy.linalg import expm

from ...dynamics import Sector
from ..rest_reference.eligible import require
from . import tree_orders as o, tree_volume as v

OUT = Path(__file__).with_suffix(".json")
MARGIN = 1.0e-3


def apparatus(key, f):
    strict, initial_lower, u, edges, flux = v.panel([key], f)
    require(initial_lower.shape == (1, 6), "three strict pairs")
    initial = np.where(initial_lower[0], 5, 4)
    launches = []
    for h in u[0]:
        w = initial.copy()
        w[h] = 0
        launches.append(tuple(w))
    sector = Sector(edges[0], dict(enumerate(launches[0])), flux[0])
    basis = np.eye(len(sector.words))[:, [sector.words.index(w) for w in launches]]
    # The even uniform placement intertwines the intact sector exactly.
    state = np.column_stack((basis.sum(axis=1) / np.sqrt(3), basis))
    gates = [expm(-1j * sector._generator(layer)) for layer in sector.layers]
    lower = (np.asarray(sector.words) == 5).astype(float)
    return strict, sector, gates, lower, state


def steps(key, f):
    strict, _, gates, lower, state = apparatus(key, f)
    for _ in range(2):
        for gate in gates:
            state = gate @ state
        probs = (abs(state) ** 2).T
        require(abs(probs.sum(1) - 1) < 1e-12, "norm")
        m = probs @ lower
        c = (lower.T * probs[:, None, :]) @ lower
        yield v.meters(np.repeat(strict, 4, axis=0), m, c)


def reads(key, f):
    first, second = steps(key, f)
    expected = v.run([key], f)
    for name in first:
        require(
            abs(first[name] - expected[name][0]) < 1.0e-10, "one-sweep charge control"
        )
    return second["entropy"].mean(axis=1), second["volume"]


def signs(x, wt):
    return {
        name: v.count(sel, wt)
        for name, sel in [
            ("up", x > MARGIN),
            ("down", x < -MARGIN),
            ("within", abs(x) <= MARGIN),
        ]
    }


def summary():
    g, slots, keys = o.unpack()
    idx = np.array([i for i, key in enumerate(keys) if len(key[1]) == 6])
    wt = np.bincount(slots[slots >= 0])[idx]
    require(wt.sum() == 115986, "eligible triples")
    output = {}
    shifts = []
    for f in v.FIELDS:
        entropy, volume = np.array([reads(keys[i], f) for i in idx]).transpose(1, 0, 2)
        ds, dv = [a[:, 1:] - a[:, :1] for a in (entropy, volume)]
        shifts.append(dv)
        row = dict(
            inventory_changes=int(3 * wt.sum()),
            entropy_change=v.interval(ds),
            volume_change=v.interval(dv),
            entropy=signs(ds, wt),
            volume=signs(dv, wt),
            entropy_up_volume_up=v.count((ds > MARGIN) & (dv > MARGIN), wt),
            entropy_up_volume_down=v.count((ds > MARGIN) & (dv < -MARGIN), wt),
            entropy_down_volume_up=v.count((ds < -MARGIN) & (dv > MARGIN), wt),
            entropy_down_volume_down=v.count((ds < -MARGIN) & (dv < -MARGIN), wt),
            examples={},
        )
        for name, pick in [
            ("both_up", (ds > MARGIN) & (dv > MARGIN)),
            ("opposite", (ds > MARGIN) & (dv < -MARGIN)),
            ("both_down", (ds < -MARGIN) & (dv < -MARGIN)),
            ("increase", (ds < -MARGIN) & (dv > MARGIN)),
        ]:
            if pick.any():
                j, k = np.unravel_index(
                    np.argmax(np.where(pick, np.minimum(abs(ds), abs(dv)), -1)),
                    pick.shape,
                )
                slot = idx[j]
                r = np.flatnonzero(slots == slot)[0]
                row["examples"][name] = dict(
                    group=int(g["id"][r]),
                    member=int(k),
                    mean_entropy=np.round(entropy[j, [0, k + 1]], 9).tolist(),
                    volume=np.round(volume[j, [0, k + 1]], 9).tolist(),
                )
        output[str(f)] = row
    a, b = shifts
    return dict(
        manifest_sha256=o.ci.g.PIN,
        orders_sha256=o.PIN,
        ordered_patterns=len(idx),
        groups=int(wt.sum()),
        threshold=MARGIN,
        fields=output,
        volume_sign_flip=v.count(
            (abs(a) > MARGIN) & (abs(b) > MARGIN) & (a * b < 0), wt
        ),
        rest_mass=None,
    )


def lookup(group):
    key, homes = v.find(group)
    require(len(homes) == 6, "six-home group")
    out = v.lookup(group)
    out["second_sweep"] = {}
    for f in v.FIELDS:
        d = list(steps(key, f))[1]
        out["second_sweep"][str(f)] = [
            dict(
                removed=home,
                **{k: np.round(val[i], 10).tolist() for k, val in d.items()},
            )
            for i, home in enumerate(
                [None, *out["first_sweep"][str(f)]["neutral_home"]]
            )
        ]
    return out


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--group", type=int)
    args = parser.parse_args()
    print(json.dumps(summary() if args.group is None else lookup(args.group), indent=2))
