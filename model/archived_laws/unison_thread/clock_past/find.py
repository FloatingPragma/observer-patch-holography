"""Search measured opportunities for a signed-interval dimension certificate."""

import numpy as np
from . import order


def profiles(chart, sign, t, sharp=True):
    """Return disjoint anchors and the order queries which are nontrivial there."""
    edges, layers = chart
    n = sign.shape[1]
    sites = np.flatnonzero(sign[t - 1]) if sharp else np.arange(n)
    out = []
    records = []
    for direction in (-1, 1):
        mask = np.zeros((n, len(sites)), bool)
        mask[sites, np.arange(len(sites))] = True
        k = t
        while 1 <= k + direction <= len(layers):
            steps = layers[k - 1] if direction < 0 else layers[k]
            if direction < 0:
                steps = reversed(steps)
            k += direction
            for group in steps:
                i, j = edges[group].T
                mask[i] = mask[j] = mask[i] | mask[j]
            who = np.flatnonzero(sign[k - 1]) if sharp else np.arange(n)
            records.extend((k, int(h)) for h in who)
            out.append(mask[who])
            if mask.all():
                break
    return sites, np.array(records), np.vstack(out).T.copy()


def signatures(mask):
    """Represent the set of queries with yes at one source as a Python bitset."""
    all_rows = (1 << mask.shape[1]) - 1
    yes = [
        int.from_bytes(x, "little")
        for x in np.packbits(mask, axis=1, bitorder="little")
    ]
    return [(all_rows ^ v, v) for v in yes], all_rows


def split(rows, pair):
    result = []
    for m in pair:
        for x in rows:
            r = x & m
            if r == 0:
                return []
            result.append(r)
    return result


def find(mask, degree, seed, budget):
    lookup, full = signatures(mask)
    gen = np.random.default_rng(seed)
    for i in range(budget):
        chosen = gen.choice(len(mask), degree, replace=False)
        rows = [full]
        for k in chosen:
            rows = split(rows, lookup[k])
            if not rows:
                break
        if rows:
            return i + 1, chosen, rows


def scan():
    info, d, _ = order.packet()
    s = d["sign"]
    chart = order.earliest(info, d["labels"])
    for t in (20, 15, 30, 22, 36, 40, 25, 53, 12, 17, 10, 14):
        sites, rec, mask = profiles(chart, s, t)
        got = find(mask, 5, 166000 + t, 30000)
        print("trial", t, mask.shape, flush=True)
        if got:
            i, chosen, rows = got
            print(
                "success", i, sites[chosen], [x.bit_count() for x in rows], flush=True
            )
            break


if __name__ == "__main__":
    scan()


def full(mask, degree=6):
    """Exhaustively extend only shattered prefixes at a fixed source label."""
    choices, universe = signatures(mask)
    census = [0] * (degree + 1)

    def visit(src, available, queries):
        census[len(src)] += 1
        if len(src) == degree:
            return src
        for j in range(available, len(choices) - (degree - len(src)) + 1):
            new = split(queries, choices[j])
            if new:
                got = visit(src + [j], j + 1, new)
                if got:
                    return got
        return None

    anchors = visit([], 0, [universe])
    return anchors, census
