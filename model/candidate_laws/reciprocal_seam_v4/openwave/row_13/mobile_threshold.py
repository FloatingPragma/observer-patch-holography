"""Paid, moving and screened quartets. Coordinates are path indices."""

from functools import lru_cache
from itertools import combinations
import json
from pathlib import Path

import numpy as np
from scipy.sparse import csr_matrix, diags
from scipy.sparse.linalg import eigsh

from . import neutral_reach as n

OUT = Path(__file__).with_suffix(".json")
G = np.pi / 4
STARTS = (144, 176, 435)
WEIGHTS = (1, 1.35, 1.25, 1, 1, 0, 0, 1.15, 1.65, 1, 1, 1, 0, 0)
PITCH = 0.115
UNIT = 10**8


def cone(start, size, slots):
    left, right = start, start + size - 1
    for t in [1] + [j % 7 + 1 for j in range(len(WEIGHTS))]:
        if slots[left - 1] == t:
            left -= 1
        if slots[right] == t:
            right += 1
    return left, right


def layout(width):
    # Three positives and one lower. The sign fixes their colour response.
    p = np.repeat(np.array(list(combinations(range(width), 4))), 4, axis=0)
    q = np.ones_like(p)
    q[np.arange(len(q)), np.arange(len(q)) % 4] = -3
    cuts = q.cumsum(axis=1)
    field = (np.diff(p, axis=1) * cuts[:, :3] ** 2).sum(axis=1) / 108
    return p, q, field


def contacts(p, q, field, width):
    """One representative per nontrivial exchange orbit. Apply electric first."""
    stride = width ** np.arange(3, -1, -1)
    key = (p @ stride) * 4 + np.arange(len(p)) % 4
    row = np.arange(len(p))
    for k in range(width - 1):
        left = p == k
        right = p == k + 1
        pair = left.any(1) & right.any(1)
        single = left.any(1) & ~pair
        lower = (left & (q == -3)).any(1)
        both = row[pair & ~((left | right) & (q == -3)).any(1)]
        i = row[single | (pair & lower)]
        j = key.searchsorted(key[i] + np.where(single[i], 4 * (left[i] @ stride), 1))
        diagonal = np.zeros(len(p))
        diagonal[i] = diagonal[j] = G
        diagonal[both] = 2 * G
        side = csr_matrix((np.ones(len(i)), (i, j)), shape=(len(p),) * 2)
        h = diags(diagonal) - G * (side + side.T)
        d = (field[i] - field[j]) / 2
        w = np.sqrt(G**2 + d**2)
        s = np.sin(w) / w
        z = np.ones(len(p), complex)
        z[both] = np.exp(-2j * G)
        z[i] = np.exp(1j * (d - G)) * (np.cos(w) - 1j * d * s)
        z[j] = np.exp(-1j * (d + G)) * (np.cos(w) + 1j * d * s)
        move = csr_matrix((1j * G * s * np.exp(-1j * G), (j, i)), shape=side.shape)
        phase = np.zeros(len(p))
        phase[i], phase[j] = d, -d
        u = diags(z) + (move + move.T) @ diags(np.exp(1j * phase))
        yield h, u


@lru_cache(maxsize=1)
def template():
    # Reuse the 16-place trial of charged_reach, including both outer edges.
    p, q, d = layout(16)
    flank = G * ((p[:, 0] == 0).astype(int) + (p[:, -1] == 15))
    k = diags(d + flank / 3) + sum(h for h, _ in contacts(p, q, d, 16)) / 3
    _, v = eigsh(k, k=1, which="SA", tol=1e-11, v0=np.ones(len(p)))
    return v[:, 0]


def flight(start, slots):
    """Prepare one branch, then turn freely for two sweeps."""
    left, right = cone(start, 16, slots)
    width = right - left + 1
    p, q, d = layout(width)
    hs = [diags(d, format="csr") for _ in range(7)]
    us = [diags(np.exp(-1j * d), format="csr") for _ in range(7)]
    for k, (h, u) in enumerate(contacts(p, q, d, width)):
        j = slots[left + k] - 1
        hs[j] += h
        us[j] = u @ us[j]
    adj = [u.conj().T.tocsr() for u in us]
    p += left
    v = np.zeros(len(p), complex)
    v[(p[:, 0] >= start) & (p[:, -1] < start + 16)] = template()
    v = adj[0] @ v
    keep = (p[:, 0] >= start - int(slots[start - 1] == 1)) & (
        p[:, -1] < start + 16 + int(slots[start + 15] == 1)
    )
    # Select a reproducible preparation with a few projected descent steps.
    # Restrict only the initial support, never the propagated answers.
    for _ in range(10):
        x = v
        costs = []
        for j, w in enumerate(WEIGHTS):
            costs.append(w * (hs[j % 7] @ x))
            x = us[j % 7] @ x
        back = costs[-1]
        for j in reversed(range(len(costs) - 1)):
            back = costs[j] + adj[j % 7] @ back
        v -= 0.028 * keep * back
        v /= np.linalg.norm(v)
    assert not np.any(v[~keep])
    # Opposite phases constant on each A pair. Columns are outward and inward.
    z = np.arange(len(slots) + 1, dtype=float)
    for k in np.flatnonzero(slots == 1):
        z[k : k + 2] = k + 0.5
    sign = 1 if start == STARTS[-1] else -1
    launch = v[:, None] * np.exp(1j * sign * PITCH * np.outer(z[p].sum(1), [1, -1]))
    x = launch
    costs = []
    for j in range(len(WEIGHTS)):
        costs.append((x.conj() * (hs[j % 7] @ x)).sum(axis=0).real)
        x = us[j % 7] @ x
    return p, q, launch, x, np.stack(costs)


def upper(slots):
    """One upper in a coherent packet. Squared removal norm two as at input."""
    z = np.zeros(len(slots) + 1, complex)
    a = np.arange(1, 102) * np.pi / 102
    u = np.sin(a) / np.sqrt(51)
    t = np.sqrt(2) / sum(u)
    z[20:121] = t * u + np.sqrt(1 - t * t) * np.sin(2 * a) / np.sqrt(51)
    costs = []
    for j in range(len(WEIGHTS)):
        k = np.flatnonzero(slots == j % 7 + 1)
        costs.append(G * np.linalg.norm(z[k] - z[k + 1]) ** 2)
        z[k], z[k + 1] = (
            (z[k] + 1j * z[k + 1]) / (1 + 1j),
            (z[k + 1] + 1j * z[k]) / (1 + 1j),
        )
    return np.array(costs), z


def pack(a):
    return np.rint(a * UNIT).astype(np.int64).tolist()


def held_a(p, q, y, slots):
    """Last switch to A without a further turn. Retain both outside edges."""
    lo, hi = p.min(), p.max()
    w = np.zeros((len(p), hi - lo + 3), np.int8)
    w[np.arange(len(p))[:, None], p - lo + 1] = q
    field = np.sum(w.cumsum(1) ** 2, axis=1) / 108
    result = field @ (abs(y) ** 2)
    # A hop into either guard has no partner amplitude in this preparation.
    codes = (w != 0).astype(int) + (w == -3)
    key = 3 ** np.arange(w.shape[1])
    label = codes @ key
    order = np.argsort(label)
    for j in np.flatnonzero(slots[lo - 1 : hi + 1] == 1):
        move = label + (codes[:, j + 1] - codes[:, j]) * (key[j] - key[j + 1])
        ix = order[np.minimum(len(p) - 1, label[order].searchsorted(move))]
        exchange = y[ix] * np.where((w[:, j] == 1) & (w[:, j + 1] == 1), -1, 1)[:, None]
        exchange[move != label[ix]] = 0
        result += G * (y.conj() * (y - exchange)).sum(0).real
    return result


def summarize(data, slots):
    result = {}
    packet, z = upper(slots)
    a = np.flatnonzero(slots == 1)
    upper_a = G * np.linalg.norm(z[a] - z[a + 1]) ** 2
    held = {}
    sums = {}
    for start, (p, q, x, y, cost) in data.items():
        probs = abs(y) ** 2 - abs(x) ** 2
        positions = np.column_stack(
            (p[q == 1].reshape(-1, 3), p[q == -3], p[:, 0], p[:, -1])
        )
        result[str(start)] = dict(shifts=pack(probs.T @ positions), price=pack(cost.T))
        held[start] = held_a(p, q, y, slots)
        # Offset of four times the observed centre from its template centre.
        offset = p.sum(1) - (4 * start + 30)
        a, index = np.unique(offset, return_inverse=True)
        masses = np.array(
            [
                np.bincount(index, weights=abs(w) ** 2)
                for w in (x[:, 0], y[:, 0], y[:, 1])
            ]
        )
        sums[start] = a, masses
    right, right_mass = sums[STARTS[-1]]
    for start in STARTS[:-1]:
        cost = data[start][-1] + data[STARTS[-1]][-1] + packet[:, None]
        result[str(start)]["total"] = pack(cost.T)
        result[str(start)]["held_A_total"] = pack(
            held[start] + held[STARTS[-1]] + upper_a
        )
        left, left_mass = sums[start]
        result[str(start)]["above_nominal"] = pack(
            np.sum((left_mass @ (left[:, None] < right[None, :])) * right_mass, axis=1)
        )
    return result


def report():
    holders, slots = n.chart()
    return dict(
        manifest=json.loads(n.f.OUT.read_bytes())["manifest"],
        unit=UNIT,
        order=["apart", "together"],
        above_order=["release", "apart", "together"],
        columns=[
            "positive 1",
            "positive 2",
            "positive 3",
            "lower",
            "first charged",
            "last charged",
        ],
        supports=[
            [a, b, holders[a], holders[b]]
            for a, b in [cone(20, 101, slots)] + [cone(s, 16, slots) for s in STARTS]
        ],
        gap=[holders[194], holders[429]],
        upper=pack(upper(slots)[0]),
        groups=summarize({s: flight(s, slots) for s in STARTS}, slots),
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
