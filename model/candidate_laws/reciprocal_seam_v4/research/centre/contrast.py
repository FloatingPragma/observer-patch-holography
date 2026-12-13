"""Turn off the weak link price after preparation. Retain its parity record."""

from collections import defaultdict
import json
from pathlib import Path

import networkx as nx

from .flight import apparatus, opening, step, Word, OFFSET, replace, STAY, MOVE, check

OUT = Path(__file__).with_name("contrast.json")


def no_price(w, i, j, k, cap):
    if (i in w.at) == (j in w.at):
        return step(w, i, j, k, cap)
    a, b = (i, j) if i in w.at else (j, i)
    t = w.at.index(a)
    if t < 3:
        return step(w, i, j, k, cap)
    f = w.electric[k] - OFFSET
    if t == 4:
        f += 3 if i == a else -3
    if f * f > cap:
        return w
    return Word(
        w.at[:t] + (b,) + w.at[t + 1 :],
        b if w.coin == a else w.coin,
        replace(w.electric, k, f + OFFSET),
        replace(w.centre, k, (w.centre[k] + 3) % 6),
    )


def trial(data, peer=3, active=True, cap=9, n=4):
    g, edges, slots, paths, *_ = data
    _, v = opening(data, cap, peer=peer)
    distances = dict(nx.all_pairs_shortest_path_length(g))
    visit = step if active else no_price
    rows = []
    for index in range(n):
        start = slots[0, 4][0] + 1 if index == 0 and peer == 4 else 0
        for k in range(start, len(edges)):
            i, j = edges[k]
            dest = defaultdict(complex)
            for w, a in v.items():
                other = visit(w, i, j, k, cap)
                if w == other:
                    dest[w] += a
                else:
                    dest[w] += a * STAY
                    dest[other] += a * MOVE
            v = {w: a for w, a in dest.items() if a}
        hist = [0.0] * (nx.diameter(g) + 1)
        for w, a in v.items():
            u, c = w.at[-2:]
            hist[distances[u][c]] += abs(a) ** 2
        assert abs(sum(hist) - 1) < 1e-12
        rows.append(
            dict(separation=[round(x, 12) for x in hist], far=round(sum(hist[3:]), 12))
        )
    return rows


def run():
    data = apparatus()
    return {
        str(peer): {
            key: trial(data, peer, active)
            for key, active in (("paid", True), ("free", False))
        }
        for peer in (3, 4)
    }


if __name__ == "__main__":
    import argparse

    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--write", action="store_true")
    result = run()
    if p.parse_args().write:
        OUT.write_text(json.dumps(result, indent=2) + "\n")
    check(result, json.loads(OUT.read_text()))
    for k, x in result.items():
        print(k, [r["far"] for r in x["free"]])
