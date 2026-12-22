"""Free flight of a signed probe and its mobile delivered neighbour."""

from collections import deque

import numpy as np
from scipy.sparse import coo_matrix

from ..motion import propagate
from .apparatus import ports

H = 1 / 1024
TIMES = (0.0, H, 2 * H, 1 / 128, 1 / 64, 1 / 32)
DEPTH = 5


def graph(
    car,
    x,
    y,
    w,
    probe,
    stock,
    k,
    written,
    parity,
    *,
    depth_limit=DEPTH,
    launch_sites=None,
    quiet_private=False,
):
    species = (probe, stock) if stock else (probe,)
    identical = stock == probe

    def ordered(state):
        return tuple(sorted(state)) if identical else tuple(state)

    initial = [ordered((p, w) if stock else (p,)) for p in (launch_sites or (x, y))]
    states = initial.copy()
    index = {s: i for i, s in enumerate(states)}
    queue = deque((s, 0) for s in states)
    rows, cols, weights = [], [], []
    mark = tuple(sorted((x, w)))
    while queue:
        state, depth = queue.popleft()
        occ = dict(zip(state, species, strict=True))
        if len(occ) != len(species):
            raise ValueError("Two defects assigned to one material port")
        # Subtract the sea energy and 6κ per mobile defect. Private references
        # remain at zero even on degree-five ports in the unit-filled sea.
        value = -6 * k * len(occ)
        if not quiet_private:
            value += sum(
                k * (6 - car.degree[p]) * ((1 + s) ** 2 - 1) for p, s in occ.items()
            )
        col = index[state]
        for a, b in sorted(
            {tuple(sorted((p, t))) for p in state for t in car.neighbours[p]}
        ):
            u, v = occ.get(a, 0), occ.get(b, 0)
            if written and (a, b) == mark:
                value += 4 * k + parity
                continue
            if u == v:
                continue
            value += k * (u - v) ** 2 + 0.5
            target = ordered(b if p == a else a if p == b else p for p in state)
            if target not in index:
                if stock and depth == depth_limit:
                    continue
                index[target] = len(states)
                states.append(target)
                queue.append((target, depth + 1))
            rows.append(index[target])
            cols.append(col)
            weights.append(-0.5)
        rows.append(col)
        cols.append(col)
        weights.append(value)
    op = coo_matrix((weights, (rows, cols)), shape=(len(states), len(states))).tocsr()
    assert (op - op.T).nnz == 0
    pairs = {}
    for i, state in enumerate(states):
        on = [v for v in state if v == x or v == y]
        if len(on) != 1:
            continue
        p = on[0]
        if not identical and state[0] != p:
            continue
        spectator = tuple(v for v in state if v != p)
        pairs.setdefault(spectator, [-1, -1])[int(p == y)] = i
    return op, states, np.array(list(pairs.values()), dtype=int).T


def terminal(car, y, probe, stock, k, written):
    x, w, _ = ports(car)
    curve = np.zeros((len(TIMES), 2, 3))
    parities = (0, 1) if written else (0,)
    for parity in parities:
        op, _, pairs = graph(car, x, y, w, probe, stock, k, written, parity)
        initial = np.zeros((op.shape[0], 2), complex)
        initial[:2] = np.array([[1, 1], [1, -1]]) / np.sqrt(2)
        for i, wave in enumerate(propagate(op, initial, TIMES)):
            assert np.max(abs((abs(wave) ** 2).sum(axis=0) - 1)) < 5e-12
            a, b = np.vstack((wave, np.zeros((1, 2))))[pairs]
            live = (abs(a) ** 2 + abs(b) ** 2).sum(axis=0)
            inward = -2 * np.imag(np.sum(a.conj() * b, axis=0))
            curve[i] += np.stack(
                ((live + inward) / 2, (live - inward) / 2, 1 - live), axis=1
            ) / len(parities)
    return np.maximum(curve, 0)
