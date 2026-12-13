"""Free charged opening with all 105 contacts active. Fresh, balanced, finite trials."""

import argparse
from collections import defaultdict
from functools import cache
from itertools import pairwise
import json
from pathlib import Path
from typing import NamedTuple

import networkx as nx

from ....reciprocal_seam import RELEASE
from ...runner import check
from ..tie_sphere.study import chart, PINS, SEED
from .rule import Contact, full, strict, share

OUT = Path(__file__).with_name("result.json")
TRIPLE = (48, 52, 56)
OFFSET = 64
STAY = (1 - 1j) / 2
MOVE = (1 + 1j) / 2


class Word(NamedTuple):
    # Position of each label 1 to 5, the site carrying the unit if any, both fields.
    at: tuple
    coin: int
    electric: bytes
    centre: bytes


def apparatus(mounted=False):
    g, order = chart(mounted)
    assert nx.girth(g) == 5
    assert nx.is_path(g, TRIPLE)
    edges = [(i, j) for _, i, j in order]
    assert all(i < j for i, j in edges)
    slots = {}
    for k, (i, j) in enumerate(edges):
        slots[i, j] = k, 1
        slots[j, i] = k, -1

    def route(r):
        return tuple(slots[e] for e in pairwise(r))

    # The centre lines of the three colours close at 52. Route the electric
    # field of the group down a common trunk to the double.
    f = [0] * len(edges)
    z = [0] * len(edges)
    for j in (48, 56):
        k, s = slots[j, 52]
        f[k] += s
        z[k] += 2 * s
    trunk = [52] + min(nx.all_shortest_paths(g, 48, 0))
    for k, s in route(trunk):
        f[k] += 3 * s
    assert max(map(abs, f)) == 3
    paths = {
        (i, j): route(r)
        for i, d in nx.all_pairs_shortest_path(g, 2)
        for j, r in d.items()
        if i != j
    }
    return g, edges, slots, paths, tuple(f), bytes(b % 6 for b in z), trunk


def replace(s, k, y):
    return s[:k] + bytes((y,)) + s[k + 1 :]


def opening(data, cap, sign=-1, peer=3):
    g, edges, slots, paths, f, z, trunk = data
    k = slots[0, peer][0]
    limits = tuple(u * u if cap is None else cap for u in f)
    c = Contact(6, 0, f[k], limits[k] - f[k] ** 2, z[k], 0)
    assert c.z == 0
    v = {}
    for x, side, direction, amp in strict(c):
        assert x.credit == 1 and direction == 2 and x.check() == c.check()
        uf = replace(bytes(a + OFFSET for a in f), k, OFFSET + x.f)
        uz = replace(z, k, x.z)
        word = Word(
            TRIPLE + ((0, peer) if x.left == 4 else (peer, 0)), (0, peer)[side], uf, uz
        )
        v[word] = complex(amp if x.left == 4 else -sign * amp)
    return limits, v


@cache
def operation(left_label, r, f, reserve, z, b):
    return full(Contact(left_label, r, f, reserve, z, b))


def step(w, i, j, k, cap, relay=True):
    if i in w.at and j in w.at:
        if relay and w.coin in (i, j):
            a, b = share(
                w.at.index(i) + 1, w.at.index(j) + 1, int(w.coin == i), int(w.coin == j)
            )
            return w._replace(coin=i if a else j)
        return w
    if i not in w.at and j not in w.at:
        return w
    a, b = (i, j) if i in w.at else (j, i)
    idx = w.at.index(a)
    left_label, r = (idx + 1, 0) if a == i else (0, idx + 1)
    x = w.electric[k] - OFFSET
    y = operation(left_label, r, x, cap - x * x, w.centre[k], int(w.coin == a))
    if (left_label, r) == (y.left, y.right):
        return w
    loc = w.at[:idx] + (b,) + w.at[idx + 1 :]
    assert y.credit <= 1 and (not y.credit or w.coin < 0)
    token = b if y.credit else (-1 if w.coin == a else w.coin)
    return Word(
        loc, token, replace(w.electric, k, y.f + OFFSET), replace(w.centre, k, y.z)
    )


def pass_once(v, edges, limits, reverse=False, mode="coherent", start=0):
    visits = list(enumerate(edges))[start:]
    if reverse:
        visits.reverse()
    a, b = (MOVE, STAY) if reverse else (STAY, MOVE)
    if mode == "whole":
        a, b = 0, 1
    if mode == "copied":
        a = b = 0.5
    for k, (i, j) in visits:
        out = defaultdict(complex)
        for w, amp in v.items():
            dest = step(w, i, j, k, limits[k], mode != "private")
            if dest == w:
                out[w] += amp
            else:
                out[w] += a * amp
                out[dest] += b * amp
        v = {w: x for w, x in out.items() if x}
    return v


def partner(w, paths):
    """Terminal paid exchange of weak labels along the read centre path."""
    u, c = w.at[-2:]
    route = paths[c, u]
    f = bytearray(w.electric)
    for k, s in route:
        assert w.centre[k] % 2 == 1
        f[k] += 3 * s
    return Word(w.at[:3] + (c, u), w.coin, bytes(f), w.centre)


def read(v, data, mode="coherent", peer=3):
    g, edges, slots, paths, *_ = data
    d = nx.single_source_shortest_path_length(g, 0)
    ans = defaultdict(float)
    for w, amp in v.items():
        u, c = w.at[-2:]
        assert w.at[:3] == TRIPLE and (u, c) in paths
        length = len(paths[u, c])
        assert (w.coin == -1 and length == 2) or (w.coin in (c, u) and length == 1)
        p = amp.real if mode == "copied" else abs(amp) ** 2
        ans["total"] += p
        pivot = w.coin
        if pivot == -1:
            i, j = edges[paths[u, c][0][0]]
            pivot = j if i == u else i
        ans["pivot_off_source"] += p * int(pivot not in (0, peer))
        ans["pivot_distance"] += p * d[pivot]
        ans["adjacent"] += p * (length == 1)
        ans["both_off_source"] += p * int(u not in (0, peer) and c not in (0, peer))
        ans["both_at_least_three"] += p * (min(d[c], d[u]) >= 3)
        ans["mean_distance_from_0"] += p * (d[c] + d[u]) / 2
        corr = (
            (amp.conjugate() * v.get(partner(w, paths), 0)).real
            if mode != "copied"
            else 0.0
        )
        ans["odd"] += (p - corr) / 2
        ans["odd_at_least_three"] += (p - corr) / 2 * (min(d[c], d[u]) >= 3)
    assert abs(ans["total"] - 1) < 2e-12
    return {k: round(x, 12) for k, x in ans.items()}


def trial(data, cap, n=16, sign=-1, mode="coherent"):
    limits, v = opening(data, cap, sign)
    if mode == "copied":
        v = {w: abs(a) ** 2 for w, a in v.items()}
    rows = [read(v, data, mode)]
    for _ in range(n):
        v = pass_once(v, data[1], limits, mode=mode)
        rows.append(read(v, data, mode))
    return rows


def first_offer(data, cap):
    """Double at 0, every other input a vacancy or a member of the colour triple."""
    _, edges, slots, _, f, z, _ = data
    at = next(j for j, e in enumerate(edges) if 0 in e)
    assert edges[at] == (0, 4)
    # Every earlier visit sees two vacancies, two equal loads, or a blocked
    # move by one exterior colour with no credit.
    for k, (i, j) in enumerate(edges[:at]):
        c = Contact(
            *[TRIPLE.index(a) + 1 if a in TRIPLE else 0 for a in (i, j)],
            f[k],
            cap - f[k] ** 2,
            z[k],
            0,
        )
        assert full(c) == c
    limits, v = opening(data, cap, peer=4)
    records = []
    for n in range(1, 18):
        v = pass_once(v, edges, limits, start=at + 1 if n == 1 else 0)
        records.append(read(v, data, peer=4))
    return records


def costs(data, n=16):
    """Every possible history, retaining even those that could interfere to zero."""
    _, edges, *_ = data
    limits, v = opening(data, (3 + 3 * n) ** 2)
    seen = set(v)
    peak = list(map(abs, data[4]))
    summary = []
    for _ in range(n):
        for k, (i, j) in enumerate(edges):
            extra = set()
            for w in seen:
                if i not in w.at and j not in w.at:
                    continue
                dst = step(w, i, j, k, limits[k])
                extra.add(dst)
                peak[k] = max(peak[k], abs(dst.electric[k] - OFFSET))
            seen |= extra
        summary.append([len(seen), max(peak) ** 2, sum(x * x for x in peak)])
    return summary


def run(mounted=False):
    data = apparatus(mounted)
    return dict(
        release=RELEASE,
        level=1,
        seed=SEED,
        manifest_sha256=PINS[1][0],
        archive_sha256=PINS[1][1],
        colours=list(TRIPLE),
        trunk=data[-1],
        activation="All 105 edges in enrolled order per pass",
        source=[0, 3],
        fresh=True,
        passes=list(range(17)),
        empty_reserves=trial(data, None),
        funded=trial(data, 81),
        small=trial(data, 9),
        even=trial(data, 81, sign=1),
        copied=trial(data, 81, mode="copied"),
        whole=trial(data, 81, mode="whole"),
        private_credit=trial(data, 81, mode="private"),
        coverage=costs(data),
        first_offer_at_0_4=first_offer(data, 9),
        first_offer_passes=list(range(1, 18)),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mounted", action="store_true")
    parser.add_argument("--write", action="store_true")
    opt = parser.parse_args()
    data = run(opt.mounted)
    if opt.write:
        OUT.write_text(json.dumps(data, indent=2) + "\n")
    check(data, json.loads(OUT.read_text()))
    for k in ("empty_reserves", "funded", "small", "even", "copied", "whole"):
        print(k, data[k][-1])
