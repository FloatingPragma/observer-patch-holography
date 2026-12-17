"""Recover the charge-compatible colours before the unmonitored control."""

import json
from itertools import product

import numpy as np
from scipy.sparse.linalg import expm_multiply

from ..crossing import pulse
from . import electric as e
from . import ordered as o


def colours():
    s = e.s
    rows = {
        r[0] + s.lens.BASE: r
        for r in json.loads((s.HERE / "sites.json").read_text())["rows"]
    }
    allowed = {h: {r[4]} for h, r in rows.items()}
    order = []
    for h, r in rows.items():
        for slot, (peer, t) in enumerate(s.lens.links(r).items()):
            j = peer + s.lens.BASE
            if not t or j in rows and h > j:
                continue
            v = bytes.fromhex(r[3])[4 + slot]
            order.append((t, h, j, v & 3, (v >> 2) & 3, r[5][slot]))
    for _, h, j, x, y, f in sorted(order):
        cases = [
            z
            for a, b in product(allowed[h], allowed.get(j, range(7)))
            if s.dynamics.LOADS[a] == x and s.dynamics.LOADS[b] == y
            for z in s.dynamics.write(a, b)
            if z.flux == f
        ]
        assert cases
        allowed[h] = {z.left for z in cases}
        if j in rows:
            allowed[j] = {z.right for z in cases}
    return [
        [
            v
            for v in sorted(allowed[h])
            if s.dynamics.LOADS[v] == bytes.fromhex(rows[h][3])[1]
        ]
        for h in e.archive()["homes"]
    ]


def setup():
    raw = e.archive()
    labels = colours()
    assert labels == [[2], [1], [0], [0], [0], [4], [1], [2]]
    sites = dict(zip(e.ALL, raw["homes"], strict=True))
    roads = [(sites[j], sites[j + 1]) for j in o.EDGES]
    z = e.s.dynamics.Sector(
        roads,
        dict(zip(raw["homes"], [w[0] for w in labels], strict=True)),
        [raw["fields_right"][i] for i in o.EDGES],
    )
    assert tuple(o.EDGES[i] for i in z.layers[-1]) == (7, 5)
    assert len(z.words) == 1680
    words = np.array(z.words)[:, [z.owners.index(sites[i]) for i in e.ALL]]
    charges = np.array(e.s.dynamics.Q)[words]
    q = (charges[:, 2:6] == 0).all(axis=1)
    pos = words == 4
    prepared = (words[:, [0, 1, 6, 7]] == [2, 1, 1, 2]).all(axis=1)
    launch = pos[:, 2:6] * prepared[:, None]
    assert np.all(launch.sum(axis=0) == 1)
    return z, q, pos, launch.astype(complex)


def read(z, q, pos, v):
    w = q & (pos[:, 4] | pos[:, 5])
    joint = (abs(v) ** 2)[w].sum(axis=0)
    guard = (abs(v) ** 2)[q].sum(axis=0)
    # Pre-arm exchange generator on BD, in units of pi/4. This question
    # uses fresh copies and retains the off-diagonal quadrature.
    swap = z.swaps[o.EDGES.index(7)]
    action = np.sum((v.conj() * (v - v[swap]))[q], axis=0).real

    def ratio(v):
        return (
            v @ o.DERIV - v.mean() * (guard @ o.DERIV) / guard.mean()
        ) / guard.mean()

    level = joint.mean() / guard.mean()
    rate = ratio(joint)
    assert 0 < level < 1
    return {
        "guard": guard.tolist(),
        "BD": joint.tolist(),
        "action": action.tolist(),
        "x_guard_rate": guard @ o.DERIV,
        "conditional_BD": level,
        "conditional_rate": rate,
        "entropy_rate_if_final_pair_marked": np.log(2 * (1 - level) / level) * rate,
        "completion_rate_if_final_pair_marked": -np.log(2) * rate,
        "conditional_action_rate_without_mark": ratio(action),
    }


def compare():
    z, q, pos, u = setup()
    ops = [pulse.generator(z, layer) for layer in z.layers]
    out = {}
    for n in range(1, 9):
        for t, op in enumerate(ops):
            if t == len(ops) - 1:
                out[n] = read(z, q, pos, u)
            u = expm_multiply(op, u)
            assert np.max(abs(u.conj().T @ u - np.eye(4))) < 1e-11
    return {"manifest": e.s.stream.PIN, "archived": colours(), "epochs": out}


if __name__ == "__main__":
    print(json.dumps(compare(), indent=2))
