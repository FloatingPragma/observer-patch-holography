"""Terminal price and free recurrence constraints on two large tagged openings."""

from functools import lru_cache
from itertools import product
from pathlib import Path
import json

import numpy as np
from scipy.linalg import expm

from . import neutral_reach as n

OUT = Path(__file__).with_suffix(".json")
Q = np.array([0, 1, 0, -3])
SHIFTS = (0, 226, 452)
G = np.pi / 4
SCALE = 10**12


def layout(lower):
    weak = 3 if lower else 2
    return np.array(
        [
            [
                0 if j == hole else weak if j - int(j > hole) == w else 1
                for j in range(4)
            ]
            for hole, w in product(range(4), range(3))
        ]
    )


def factors(lower, incoming, start, slot):
    w = layout(lower)
    cuts = incoming + np.cumsum(Q[w], axis=1)
    field = (cuts[:, :-1] ** 2).sum(1) / 108
    powers = []
    for turn in range(1, 8):
        h = np.diag(field)
        correction = np.ones(len(w), complex)
        for k in range(-1, 4):
            if not 0 <= start + k < len(slot) or slot[start + k] != turn:
                continue
            if k in (-1, 3):
                q = Q[w[:, 0 if k == -1 else -1]]
                e = incoming if k == -1 else cuts[:, -1]
                next_e = e + q if k == -1 else e - q
                d = (next_e**2 - e**2) / 216
                a = np.hypot(G, d)
                correction[q != 0] *= (
                    np.exp(-1j * (G + d)) * (np.cos(a) + 1j * d * np.sin(a) / a)
                )[q != 0]
                correction[w[:, 0 if k == -1 else -1] == 2] *= (1 - 1j) / 2
            else:
                v = w.copy()
                v[:, [k, k + 1]] = w[:, [k + 1, k]]
                p = np.all(w[:, None, :] == v[None, :, :], axis=-1)
                h += G * (np.eye(12) - p)
        powers.append(correction[:, None] * expm(-1j * h))
    return powers


def return_scan(side, slot):
    @lru_cache(maxsize=None)
    def get(weak, incoming, start):
        return factors(weak, incoming, start, slot)

    ids = np.array(
        [
            z
            for z in product(range(12), repeat=3)
            if all(i // 3 == 3 or j // 3 == 0 for i, j in zip(z, z[1:]))
        ]
    )
    assert len(ids) == 270
    rows = []
    for minority in range(3):
        factors3 = []
        e = 0 if side == "N" else -3
        for i, start in enumerate(SHIFTS):
            weak = (i == minority) == (side == "P")
            factors3.append(get(weak, e, start))
            e += -1 if weak else 2
        assert e == 0
        for j in range(7):
            out = np.ones((270, 270), complex)
            for idx, p in zip(ids.T, factors3, strict=True):
                op = np.linalg.multi_dot((p[j:] + p[:j])[::-1])
                out *= op[np.ix_(idx, idx)]
            rows.append(np.linalg.svd(out, compute_uv=False)[0])
    return np.array(rows).reshape(3, 7)


def arrival():
    """First matching of N. Every other contact touches two vacancies."""
    from scipy.sparse.csgraph import connected_components

    data, x = n.pair.lines("N", json.loads(n.pair.N_PHASE.read_bytes()))
    guide, _ = n.pair.t.f.panel("N")
    assert np.array_equal(data[0], guide.data[0])
    h = guide.generator([2, 6]).tocsr()
    count, cls = connected_components(h, directed=False)
    arms = x.reshape(-1, 2)
    price = arms.conj().T @ (h @ arms)
    vals = []
    lifted = []
    for k in range(count):
        sel = np.flatnonzero(cls == k)
        m = h[sel][:, sel].toarray()
        v, u = np.linalg.eigh(m)
        assert np.linalg.norm(m @ u - u * v) < 1e-11
        vals.extend(v)
        lifted.extend(u.conj().T @ arms[sel])
    vals = np.array(vals)
    high = np.array(lifted)[vals >= 4]
    assert min(abs(vals - 4)) > 0.006
    assert max(vals) < 4.735
    rates = n.pair.t.facts(high.conj().T @ high)
    return dict(
        components=int(count),
        largest_block=int(np.bincount(cls).max()),
        mean=n.pair.t.facts(price),
        above_four=rates,
        maximum=int(round(max(vals) * SCALE)),
    )


def receipt():
    h, s = n.chart()
    assert np.flatnonzero(s == 7).tolist() == [45]
    data = dict(
        manifest=json.loads(n.f.OUT.read_bytes())["manifest"],
        windows=[h[k : k + 4] for k in SHIFTS],
        scale=SCALE,
        origin_N=arrival(),
    )
    for side in "NP":
        a = return_scan(side, s)
        data[side] = np.rint(a * SCALE).astype(int).tolist()
    return data


if __name__ == "__main__":
    OUT.write_text(json.dumps(receipt(), indent=2) + "\n")
