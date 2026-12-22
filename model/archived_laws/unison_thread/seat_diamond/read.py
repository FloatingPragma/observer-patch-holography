"""Decode two load registers and compare with the transfer meters at consent."""

from base64 import b64decode
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
import gzip
import json
import math
import sys

import numpy as np

from . import settle as s


def require(ok, msg):
    if not ok:
        raise ValueError(msg)


def reached(b):
    # Even allowing both endpoint histories to continue at every meeting,
    # the two tracked doubles can meet only one common vacancy.
    n = b["initial"]
    origins = [{i} for i in range(len(n))]
    meet = {215: set(), 292: set()}
    require((n.count(0), n.count(2), n[215], n[292]) == (33, 15, 2, 2), "open loads")
    for e in b["order"]:
        i, j = b["mesh"].pair[e]
        group = origins[i] | origins[j]
        origins[i] = origins[j] = group
        for a in meet.keys() & group:
            meet[a].update(v for v in group if n[v] == 0)
    require(meet == {215: {138}, 292: {138}}, "possible early stop")


def regions(b, v):
    h = b["h"]
    shells = [{v}]
    for _ in range(4):
        shells.append(s.expand(h, shells[-1]))

    def timed(k):
        return {
            (i, 3 + j) for j in range(1 - k, k) for i in shells[k + j] & shells[k - j]
        }

    inner = timed(1)
    outer = timed(2)
    require(inner < outer and (105, 3) in inner and (107, 3) in inner, "bad nesting")
    return inner, outer


def observations(b, v):
    inner, outer = regions(b, v)

    def entries(area):
        return tuple(
            (i, t, tuple(b["lab"][t - 1, i]), tuple(b["code"][t - 1, i]))
            for i, t in sorted(area)
            if t < 4
        )

    return entries(inner), entries(outer)


def check_packet(b, key, row):
    m, swap, fresh = key
    require(row["prefix"] == b["prefix"] and row["writes"] >= 5, "wrong past or tip")
    require(len(set(row["local"])) == 4 and len(row["active"]) == 64, "receipts")
    w = np.frombuffer(b64decode(row["words"]), "u1").astype(int)
    win = np.unpackbits(np.frombuffer(b64decode(row["winners"]), "u1"))
    require(len(win) == len(w) == 480 and (w <= 80).all(), "words")
    if not fresh:
        want = np.array(b["wins"])
        want[list(swap)] ^= 1
        require(np.array_equal(win, want), "different swaps")
    a, other, x, y = w // 27, w // 9 % 3, w // 3 % 3, w % 3
    total = a + other
    require(
        np.array_equal(x, total // 2 + total % 2 * win)
        and np.array_equal(x + y, total),
        "incorrect decision",
    )
    before = np.empty((320, 3), int)
    after = np.empty_like(before)
    ii, jj = b["mesh"].pair.T
    for i, j, start, end in ((ii, jj, a, x), (jj, ii, other, y)):
        slot = (b["lab"][3, i] == j[:, None]).argmax(1)
        before[i, slot] = start
        after[i, slot] = end
    require(
        np.array_equal(before[:, 0], b["initial"])
        and np.array_equal(before[:, 1:], after[:, :-1]),
        "discontinuous reports",
    )
    require(
        row["edges"]
        == sorted(set.union(*(set(z["seen"]) for z in b["regions"].values()))),
        "meter aperture",
    )
    return w


def tree(book, rows, words, m, v):
    prior = book[m]["regions"][v]["prior"]
    nodes = {}
    leaves = {}
    for key in s.branches(book, rows, m, v):
        path = ()
        swap = key[1]
        visited = []
        for e in prior:
            w = int(words[key][e])
            k = path, e
            require(nodes.setdefault(k, w // 9) == w // 9, "inconsistent inputs")
            if (w // 27 + w // 9 % 3) % 2:
                visited.append(e)
                require(nodes.setdefault(path, e) == e, "different next edge")
                path += ((e, int(w // 3 % 3 > w % 3)),)
        require(tuple(e for e in visited if e in swap) == swap, "unused swap")
        require(path not in nodes and path not in leaves, "duplicate leaf")
        leaves[path] = key
    require(not leaves.keys() & nodes.keys(), "branch below terminal")
    for path in leaves:
        for j, (edge, bit) in enumerate(path):
            peer = path[:j] + ((edge, 1 - bit),)
            require(peer in nodes or peer in leaves, "missing companion")
    weights = {k: 2.0 ** -len(p) for p, k in leaves.items()}
    require(sum(weights.values()) == 1, "missing probability")
    return weights


def distribution(matrix, p):
    out = Counter()
    for x, w in zip(matrix, p, strict=True):
        out[tuple(x)] += float(w)
    require(sum(out.values()) == 1, "normalization")
    return out


def entropy(hist):
    return -math.fsum(w * math.log2(w) for w in hist.values())


def H(matrix, p):
    return entropy(distribution(matrix, p))


def validate(arm, truth):
    surprise = [-math.log2(w) for w in truth.values()]
    mean = entropy(truth)
    var = math.fsum(
        w * (loss - mean) ** 2 for w, loss in zip(truth.values(), surprise, strict=True)
    )
    observed = [-math.log2(truth[tuple(row)]) for row in arm]
    diff = sum(observed) - len(arm) * mean
    return dict(
        samples=len(arm),
        expected_bits=mean,
        observed_bits=sum(observed) / len(arm),
        total_difference=diff,
        total_variance=var * len(arm),
    )


def score(rows, words, weights, edges, m, bg):
    keys = list(weights)
    p = np.array(list(weights.values()))
    w = np.array([words[k][edges] for k in keys])
    a, b, x = w // 27, w // 9 % 3, w // 3 % 3
    r = x - (a + b) / 2
    odd = (a + b) % 2
    meter = np.array(
        [[rows[k]["meter"][rows[k]["edges"].index(e)] for e in edges] for k in keys]
    )
    observed = distribution(w, p)
    info = entropy(observed)
    choices = float(p @ odd.sum(1))
    measured = 4 * float(p @ (r * (meter - (b - a) / 2)).sum(1))
    np.testing.assert_allclose(p @ r, 0, atol=1e-14)
    np.testing.assert_allclose(np.ptp(meter - (x - a), axis=0), 0, atol=1e-12)
    np.testing.assert_allclose(measured, choices, atol=1e-12)
    incoming = []
    for j in range(len(edges)):
        start = H(w[:, :j], p)
        mid = H(np.column_stack([w[:, :j], w[:, j] // 9]), p)
        end = H(w[:, : j + 1], p)
        incoming.append(mid - start)
        require(abs(end - mid - p @ odd[:, j]) < 1e-12, "conditional split")
    require(abs(info - choices - sum(incoming)) < 1e-12, "chain")
    # Keep external preferences as recorded in the original run.
    fixed = np.array([set(k[1]) <= set(edges) for k in keys])
    pf = 2.0 ** (-odd[fixed].sum(1))
    frozen = distribution(w[fixed], pf)
    require(abs(entropy(frozen) - pf @ odd[fixed].sum(1)) < 1e-12, "frozen arrivals")
    # A different conditional control fixes every exterior arrival.
    previous = {}
    inputs = np.ones(len(w), bool)
    for e in bg["order"]:
        for endpoint, values in zip(bg["mesh"].pair[e], (a, b), strict=True):
            if e in edges and previous.get(endpoint) not in edges:
                field = values[:, edges.index(e)]
                inputs &= field == field[keys.index((m, (), 0))]
            previous[endpoint] = e
    mass = float(sum(p[inputs]))
    restricted = Counter()
    for row, prob in zip(w[inputs], p[inputs], strict=True):
        restricted[tuple(row)] += float(prob) / mass
    fresh = [words[m, (), i][edges] for i in range(1, s.CHECK + 1)]
    return dict(
        outputs=len(observed),
        entropy=info,
        fair=choices,
        projection=measured,
        by_edge={e: float(v) for e, v in zip(edges, p @ odd, strict=True)},
        inputs=sum(incoming),
        marginals=sum(H(w[:, j : j + 1], p) for j in range(len(edges))),
        reached=entropy(weights),
        preferences=entropy(frozen),
        fixed_inputs=entropy(restricted),
        fixed_probability=mass,
        control_misses=sum(tuple(t) not in frozen for t in fresh),
        validation=validate(fresh, observed),
    )


def summary(cases, part):
    arms = [c[part] for c in cases.values()]

    def compare(fn):
        equal, unequal = [
            np.mean(
                [fn(c[part]) for c in cases.values() if (c["word"] in (0, 40)) == test]
            )
            for test in [True, False]
        ]
        return dict(
            equal=float(equal),
            unequal=float(unequal),
            difference=float(unequal - equal),
        )

    stats = {}
    for k in (
        "entropy",
        "fair",
        "projection",
        "inputs",
        "marginals",
        "reached",
        "preferences",
        "fixed_inputs",
    ):
        stats[k] = compare(lambda a: a[k])
    edges = {
        e: compare(lambda a: a["by_edge"][e])["difference"]
        for e in sorted(arms[0]["by_edge"])
    }
    error = sum(c["validation"]["total_difference"] for c in arms)
    var = sum(c["validation"]["total_variance"] for c in arms)
    return dict(
        metrics=stats,
        extra_bits=stats["entropy"]["difference"],
        slope_bits=-1 - stats["entropy"]["difference"],
        gap_bits=1 - stats["entropy"]["difference"],
        by_edge=edges,
        fresh_z=error / math.sqrt(var),
        frozen_misses=sum(c["control_misses"] for c in arms),
    )


def report(book, rows):
    require(rows.keys() == s.tasks(book, rows), "case set")
    known = json.loads((s.run.VIEW / "manifest.json").read_bytes())["cases"]
    words = {k: check_packet(book[k[0]], k, z) for k, z in rows.items()}
    for m, b in book.items():
        reached(b)
        require(
            rows[m, (), 0]["full"] == known[f"{m:03}"]["full"], "unmatched original"
        )
    out = {}
    for v in s.ANCHORS:
        inner, outer = regions(book[0], v)
        registers = [observations(b, v) for b in book.values()]
        require(
            len({b["word"] for b in book.values()})
            == len({entry[0] for entry in registers})
            == 6,
            "not six words",
        )
        cases = {}
        for m, b in book.items():
            w = tree(book, rows, words, m, v)
            reg = b["regions"][v]
            cases[m] = dict(
                word=b["word"],
                leaves=len(w),
                prerequisites=len(reg["prior"]),
                **{k: score(rows, words, w, reg[k], m, b) for k in ("seen", "own")},
            )
        out[str(v)] = dict(
            inner=len(inner),
            outer=len(outer),
            cases=cases,
            summary={k: summary(cases, k) for k in ("seen", "own")},
        )
    return dict(
        archive=s.s.digest(s.ARCHIVE),
        runs=len(rows),
        fresh=len(s.MASKS) * s.CHECK,
        writes=sorted(set(r["writes"] for r in rows.values())),
        anchors=out,
    )


def replay_one(r):
    return s.packet(s.execute(s.name(r)), r["setting"]) == r


def load(replay=False):
    data = json.loads(gzip.decompress(s.ARCHIVE.read_bytes()))
    require(data["pin"] == s.pin(), "source")
    rows = {s.name(row): row for row in data["rows"]}
    require(len(rows) == len(data["rows"]), "duplicates")
    if replay:
        with ProcessPoolExecutor(max_workers=4) as pool:
            require(all(pool.map(replay_one, rows.values())), "replay")
    return rows


if __name__ == "__main__":
    print(
        json.dumps(
            report(s.outlines(), load("--replay" in sys.argv)),
            indent=2,
            allow_nan=False,
        )
    )
