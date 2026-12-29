"""Audit raw ticket order, anchor reachability, affine fitting, and strict calendars."""

from argparse import ArgumentParser
from collections import defaultdict
from fractions import Fraction as Q
import gzip
import json
from pathlib import Path

from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import breadth_first_order


def graphs(words, sites, orig):
    anchors = {45: {}, 66: {}}
    contacts = defaultdict(dict)
    local = []
    n = 0
    for key, w in words.items():
        h = int(key)
        peers = sites[key]
        assert len([v for v in peers["near"] if str(v) in sites]) == len(
            set(v for v in peers["near"] if str(v) in sites)
        )
        start = n
        if h in anchors:
            credit = orig[key]["credit"]
            anchors[h][credit] = n
        for i, v in enumerate(bytes.fromhex(w), 1):
            code = v & 7
            assert code <= 5
            e = start + i
            local.append((e - 1, e))
            if code < 3:
                k = peers["near"][code]
                if str(k) not in sites:
                    continue
                pair = (h, k)
                role = "s"
            else:
                k = peers["priority"][code - 3]
                assert h in sites[str(k)]["near"]
                pair = (k, h)
                role = "r"
                if h in anchors:
                    credit += 1
                    anchors[h][credit] = e
            contacts[pair].setdefault(role, []).append((e, v >> 3))
        n += 1 + len(w) // 2
    direct = []
    other = []
    for (h, k), v in contacts.items():
        edges = direct if {h, k} == {45, 66} else other
        assert len(v["s"]) == len(v["r"])
        for (a, flag), (b, got) in zip(v["s"], v["r"], strict=True):
            assert flag == got
            edges.append((a, b))
    return n, anchors, local, direct, other


def reach(n, anchors, edges):
    i, j = zip(*edges)
    G = coo_matrix(([1] * len(i), (i, j)), shape=(n, n)).tocsr()
    backwards = G.T.tocsr()

    def levels(g, node):
        return set(
            breadth_first_order(
                g, node, directed=True, return_predecessors=False
            ).tolist()
        )

    a = anchors[45]
    lows = {}
    ups = {}
    for t, node in anchors[66].items():
        earlier = levels(backwards, node)
        later = levels(G, node)
        aa = [u for u, v in a.items() if v in earlier]
        bb = [u for u, v in a.items() if v in later]
        if aa:
            lows[t] = max(aa)
        if bb:
            ups[t] = min(bb)
    return lows, ups


def feasible(lower, upper, slow, fast, delta):
    # Bellman–Ford feasibility of x_v <= x_u + c, independently of intercept.
    ts = sorted(set(lower) | set(upper))
    ts = list(range(ts[0], ts[-1] + 1))
    z = ts[0] - 1
    edge = [(z, t, b - delta) for t, b in upper.items()] + [
        (t, z, -a - delta) for t, a in lower.items()
    ]
    edge += [(u, v, fast) for u, v in zip(ts, ts[1:])] + [
        (v, u, -slow) for u, v in zip(ts, ts[1:])
    ]
    d = {u: Q(0) for u in [z, *ts]}
    for _ in range(len(d)):
        changed = False
        for u, v, w in edge:
            if d[v] > d[u] + w:
                d[v] = d[u] + w
                changed = True
        if not changed:
            return True
    return False


def check(lower, upper, ref):
    floor = max(
        (Q(a - b, j - k) for j, a in lower.items() for k, b in upper.items() if j > k),
        default=Q(0),
    )
    ceiling = min(
        Q(b - a, k - j) for j, a in lower.items() for k, b in upper.items() if j < k
    )
    assert all(lower[k] < upper[k] for k in lower.keys() & upper.keys())
    e = Q(1, 1000)
    if floor <= ceiling:
        assert list(map(Q, ref["constantRateInterval"])) == [max(Q(0), floor), ceiling]

        def intercept(r):
            return min(b - r * t for t, b in upper.items()) - max(
                a - r * t for t, a in lower.items()
            )

        assert (
            intercept(floor) == intercept(ceiling) == 0
            and intercept((floor + ceiling) / 2) > 0
        )
        assert intercept(floor - e) < 0 and intercept(ceiling + e) < 0
        return dict(
            affineOpenInterval=[str(floor), str(ceiling)],
            interiorInterceptWidth=str(intercept((floor + ceiling) / 2)),
        )
    assert Q(ref["fastestAtMost"]) == ceiling and Q(ref["slowestAtLeast"]) == floor
    assert Q(ref["requiredStretch"]) == floor / ceiling
    assert feasible(lower, upper, ceiling, floor, Q(0))
    assert not feasible(lower, upper, ceiling + e, floor, Q(0)) and not feasible(
        lower, upper, ceiling, floor - e, Q(0)
    )
    assert not feasible(lower, upper, ceiling, floor, e)
    assert feasible(lower, upper, ceiling - e, floor + e, e / 10)
    return dict(
        stretchInfimum=str(floor / ceiling),
        closedRealisation=True,
        positiveDelayAtInfimum=False,
        strictFeasibleWithTickBounds=[str(ceiling - e), str(floor + e)],
        crossAnchorMargin="1/10000",
    )


if __name__ == "__main__":
    p = ArgumentParser(description=__doc__)
    p.add_argument("cal", type=Path, nargs="?", default=Path(__file__).resolve().parent)
    a = p.parse_args()
    if not __debug__:
        p.error("Enable assertions.")
    a.cal = a.cal.resolve()
    range_root = a.cal.parents[1]
    cut = next(x for x in a.cal.parents if x.name == "cut_variance")
    data = json.load(gzip.open(range_root / "range-books.json.gz", "rt"))
    sites = json.load(gzip.open(cut / "books-202-1500.json.gz", "rt"))["sites"]
    ref = json.loads((a.cal / "calendars.json").read_bytes())
    results = {}
    for m, entry in data.items():
        for s, stage in entry["stages"].items():
            for typ in ("ordinary", "immediate"):
                n, aa, loc, di, ot = graphs(
                    stage[typ]["words"], sites, stage["origins"]
                )
                key = f"{m}/{s}/{typ}"
                results[key] = {}
                for mode, edges in (("direct", di), ("bypass", ot), ("all", di + ot)):
                    lo, hi = reach(n, aa, loc + edges)
                    results[key][mode] = check(lo, hi, ref[key][mode])
    assert results == json.loads((a.cal / "audit.json").read_bytes())
    print("Independently verified 36 closed bounds and strict clock comparisons.")
