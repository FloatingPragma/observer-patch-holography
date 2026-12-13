"""Calibrate the resident visitors in one stopped history. Exact rational replay."""

import json
from fractions import Fraction as F

import numpy as np

from model.candidate_laws.reciprocal_seam import electric
from model.candidate_laws.reciprocal_seam.openwave.row_01.bridge_price import run

TIP, INNER, OUTER, SPARE = 732, 726, 1049, 1051
BRIDGE = (INNER, OUTER)
ROUTE = ((TIP, INNER), (SPARE, OUTER), BRIDGE)


def source():
    contact = next(g for g in run.geometry() if g["contact"] == list(BRIDGE))
    assert TIP in contact["inner"] and SPARE in contact["outer"]
    with np.load(run.SPHERE, allow_pickle=False) as data:
        row, links, saved = data["primary_rows"], data["neighbors"], data["electric"]
        rank = np.ascontiguousarray(row[:, 8:14]).view("<u2")
        assert [int(row[i, 0]) for i in (TIP, INNER, OUTER, SPARE)] == [2, 0, 2, 0]
        edges = []
        for x, y in ROUTE:
            i, j = list(links[x]).index(y), list(links[y]).index(x)
            assert rank[x, i] == rank[y, j] != 0 and saved[x, i] == -saved[y, j]
            edges.append(
                [
                    x,
                    i,
                    y,
                    j,
                    int(rank[x, i]),
                    int(row[x, 4 + i]),
                    int(row[y, 4 + j]),
                    int(saved[x, i]),
                ]
            )
        assert edges[-1][4:] == [9, 24, 18, -3]
        assert [e[4] for e in edges[:2]] == [13, 10]
        # Only the bridge opens on the four owners, including the appointments
        # after rank 9. This also checks that a later probe finds its visitors.
        contacts = []
        for i in (TIP, INNER, OUTER, SPARE):
            for slot, j in enumerate(links[i]):
                if rank[i, slot] and {i, j} != set(BRIDGE):
                    assert row[i, 4 + slot] >> 4 == 0 and saved[i, slot] == 0
                    contacts.append(int(rank[i, slot]))
        assert sorted(contacts) == [8, 10, 10, 11, 12, 13, 13]
    return edges


def replay(t, word, opening=0, scale=F(1, 18), offset=0):
    """Word is the label at the original vacancy. Coins give identical shifts."""
    t = F(t)
    q = [0, 1, 1, 1, -3 * t, -3 * (1 - t), -3]
    stock = {TIP: 6, INNER: 0, OUTER: 6, SPARE: 0}
    links = dict.fromkeys(ROUTE, 0)
    links[BRIDGE] = F(opening)
    log = []

    def swap(edge):
        i, j = edge
        x, y = stock[i], stock[j]
        before = links[edge]
        term = electric.swap_term(x, y, before)
        stock[i], stock[j] = term.left, term.right
        after = before + q[term.left] - q[x]
        assert after - before == q[y] - q[term.right]
        if not t:
            assert after == term.flux
        links[edge] = after
        log.append([i, j, x, y, str(after - before)])
        if edge == BRIDGE and (x, y) == (6, 0):
            return scale * (after**2 - before**2) + offset

    def visit():
        old = stock.copy(), links.copy()
        for edge in ROUTE:
            charge = swap(edge)
        for edge in reversed(ROUTE):
            swap(edge)
        assert (stock, links) == old and charge is not None
        return charge

    p0 = visit()
    old = stock.copy(), links.copy()
    swap(BRIDGE)
    pd = swap(BRIDGE)
    assert (stock, links) == old
    hits = [a for a in electric.repair_terms(0, 6, links[BRIDGE]) if a.left == word]
    assert {a.collar[0] for a in hits} == {0, 1}
    assert sum(a.amplitude**2 for a in hits) * 2 == 1
    a = hits[0]
    stock[INNER], stock[OUTER] = a.left, a.right
    j = q[a.left]
    assert j == q[6] - q[a.right]
    links[BRIDGE] += j
    if not t:
        assert links[BRIDGE] == a.flux
    pj = visit()
    assert len(log) == 14
    return {
        "outward_change": str(j),
        "prices": list(map(str, [p0, pd, pj])),
        "share": str((pj - p0) / (pd - p0)) if pd != p0 else None,
        "swaps": log,
    }


def record():
    return {
        "manifest": run.MANIFEST,
        "sphere": run.SPHERE_HASH,
        "edge_columns": [
            "owner",
            "slot",
            "peer",
            "back",
            "rank",
            "local",
            "remote",
            "sharp_change",
        ],
        "edges": source(),
        "swap_columns": ["owner", "peer", "prior_label", "peer_label", "change"],
        "trial": {
            str(t): {str(k): replay(t, k) for k in (4, 5)}
            for t in [0, F(1, 3), F(1, 4), F(1, 2)]
        },
    }


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    print(json.dumps(record(), indent=2))
