"""Bound propagation outside the terminal mirror using the caller's receipt clock."""

from collections import Counter, defaultdict
from fractions import Fraction as Q
from math import lcm
from graphlib import TopologicalSorter
from itertools import combinations_with_replacement
from pathlib import Path
import gzip
import json

HERE = Path(__file__).resolve().parent


def load(path):
    with gzip.open(path, "rt") as f:
        return json.load(f)


def history(words, chart):
    parents = {}
    send, recv = defaultdict(list), defaultdict(list)
    for home, raw in words.items():
        home = int(home)
        for i, w in enumerate(bytes.fromhex(raw), 1):
            tag, op = divmod(w, 8)
            assert op < 6
            n = home, i
            parents[n] = {(home, i - 1)} if i > 1 else set()
            if op < 3:
                peer = chart[str(home)]["doors"][op]
                if peer is not None:
                    send[home, peer].append((n, tag))
            else:
                peer = chart[str(home)]["incoming"][op - 3]
                assert peer is not None
                recv[peer, home].append((n, tag))
    assert send.keys() == recv.keys()
    for link, issues in send.items():
        for (u, a), (v, b) in zip(issues, recv[link], strict=True):
            assert a == b
            parents[v].add(u)
    return parents


def project(parents, order, points):
    anchored = {n: i for i, n in enumerate(points, 1)}
    past, future = {}, {}
    for n in order:
        oldest = max((past.get(p, 0) for p in parents[n]), default=0)
        past[n] = anchored.get(n, oldest)
        assert n not in anchored or oldest < past[n]
    for n in reversed(order):
        if n in anchored:
            assert n not in future or anchored[n] < future[n]
            future[n] = anchored[n]
        if n in future:
            for p in parents[n]:
                future[p] = min(future.get(p, future[n]), future[n])
    return past, future


def first(page, home, want_receipt, bit, positive):
    return next(
        (
            (home, i)
            for i, v in enumerate(page, 1)
            if (v % 8 >= 3) == want_receipt and bool(v // 8 & bit) == positive
        ),
        None,
    )


def nodes(row, caller, mirror, positive):
    out = []
    for home, receipt, bit, meta in (
        (caller, False, 1, row["issues"][0]),
        (mirror, True, 1, row["readings"][1]),
        (mirror, False, 2, row["issues"][1]),
        (caller, True, 2, row["readings"][0]),
    ):
        page = bytes.fromhex(row["words"][str(home)])
        found = first(page, home, receipt, bit, positive)
        assert (found is None) == (meta is None)
        if found:
            assert sum(v % 8 >= 3 for v in page[: found[1]]) == meta[1]
        out.append(found)
    return out


def envelope(points, past, future):
    assert all(n in future and past[n] > 0 for n in points)
    intervals = [(past[n], future[n]) for n in points]
    assert intervals[-1][0] == intervals[-1][1]
    assert all(lo < hi for lo, hi in intervals[:3])
    corners = sorted({tick for box in intervals for tick in box})
    total = []
    for t in combinations_with_replacement(corners, 4):
        if all(lo <= x <= hi for x, (lo, hi) in zip(t, intervals, strict=True)):
            a, b, c, d = t
            total.append((b - a + d - c, t))
    return min(total)[0], max(total)[0]


def reach_selected(parents, order, selected):
    index = {n: i for i, n in enumerate(sorted(selected))}
    ancestors = {}
    for n in order:
        mask = 0
        for p in parents[n]:
            mask |= ancestors[p]
        ancestors[n] = mask | ((1 << index[n]) if n in index else 0)
    return {n: ancestors[n] for n in selected}, index


def check_extension(parents, order, fixed):
    """Construct a strict full-DAG extension in integer sub-ticks."""
    spacing = lcm(*(Q(t).denominator for t in fixed.values())) * (len(order) + 1)
    anchors = {n: int(spacing * t) for n, t in fixed.items()}
    floor = min(anchors.values()) - len(order) - 1
    dates = {}
    for n in order:
        earliest = max((dates[p] for p in parents[n]), default=floor) + 1
        if n in anchors:
            assert earliest <= anchors[n]
            dates[n] = anchors[n]
        else:
            dates[n] = earliest


def rates(past, future, remote):
    """Necessary slopes obtained from two dated remote receipts at a time."""
    lower, upper = [], []
    for j, later in enumerate(remote):
        for i, early in enumerate(remote[:j]):
            if past[later] > 0 and early in future:
                lower.append((Q(past[later] - future[early], j - i), i + 1, j + 1))
            if past[early] > 0 and later in future:
                upper.append((Q(future[later] - past[early], j - i), i + 1, j + 1))
    return max(lower), min(upper)


BAD = {"01/10 EE", "11/00 EE"}
SCALES = (1, Q(9, 20), Q(9, 10), Q(9, 20))


def check_chart(parents, order, caller, ticks, paths, proof, spoke, rim):
    keys = sorted({n for abc in paths.values() for n in abc} - set(ticks))
    den, nums = proof
    fixed = {n: Q(j) * SCALES[caller] for j, n in enumerate(ticks, 1)}
    fixed.update({n: Q(t, den) for n, t in zip(keys, nums, strict=True)})
    for (_, b, _, _), points in paths.items():
        a, m, t, d = (fixed[n] for n in points)
        assert a < m < t < d
        assert m - a + d - t == (spoke if min(caller, b) == 0 else rim)
    check_extension(parents, order, fixed)


def check():
    panel = load(HERE.parents[2] / "held.json.gz")
    marks = {
        kind: load(HERE.parent / (kind + ".json.gz")) for kind in ("fresh", "notch")
    }
    charts = load(HERE / "charts.json.gz")
    assert charts.keys() == panel["samples"].keys() - BAD
    vs = panel["vertices"]
    counts = Counter()
    ceilings = Counter()
    tested = 0
    for name, setup in panel["samples"].items():
        raw = setup["zero"]
        parents = history(raw, panel["roster"])
        order = list(TopologicalSorter(parents).static_order())
        pages = {int(h): bytes.fromhex(s) for h, s in raw.items()}
        # Repeated copies share the work graph when the marker channels are hidden.
        masking = bytes(x & ~24 for x in range(256))
        baseline = {h: s.translate(masking) for h, s in pages.items()}
        ticks = {
            v: [(v, i) for i, w in enumerate(pages[v], 1) if w % 8 >= 3] for v in vs
        }
        paths = defaultdict(dict)
        for kind, data in marks.items():
            assert data["vertices"] == vs
            for tag, row in data["samples"][name].items():
                assert baseline == {
                    int(h): bytes.fromhex(s).translate(masking)
                    for h, s in row["words"].items()
                }
                a, b, g, h = map(int, tag.split("/"))
                points = nodes(row, vs[a], vs[b], kind == "fresh")
                if any(n is None for n in points):
                    continue
                assert h >= 0
                paths[a][kind, b, g, h] = points
                counts[kind] += 1
        nesting = []
        for a, targets in paths.items():
            clock = ticks[vs[a]]
            past, future = project(parents, order, clock)
            for b in range(a + 1, 4):
                lo, hi = rates(past, future, ticks[vs[b]])
                assert lo[0] >= hi[0]
                if name == "00/11 EE" and (a, b) == (0, 1):
                    assert lo == (2, 72, 73) and hi == (Q(1, 2), 67, 69)
                tested += 1
            ancestor, index = reach_selected(
                parents, order, {n for pts in targets.values() for n in pts}
            )
            for key, pts in targets.items():
                for left, right in zip(pts, pts[1:]):
                    assert left != right and ancestor[right] & (1 << index[left])
                low, high = envelope(pts, past, future)
                assert low == 0 and high > 0
                ceilings[key[0], high] += 1
                # A dwell can change the reply issue while the other three events coincide.
                for k, other in targets.items():
                    if k[1] != key[1]:
                        continue
                    if not (
                        pts[0] <= other[0]
                        and pts[1] >= other[1]
                        and pts[2] <= other[2]
                        and pts[3] >= other[3]
                    ):
                        continue
                    if other != pts:
                        nesting.append((a, key, k))
            if name in charts:
                for spoke in (Q(4, 5), Q(13, 16)):
                    for rim in (Q(1), Q(5, 4)):
                        proof = charts[name][f"{spoke}/{rim}"][a]
                        check_chart(
                            parents, order, a, clock, targets, proof, spoke, rim
                        )
        assert nesting == (
            [(2, ("fresh", 1, 9, 0), ("fresh", 1, 9, 3))] if name in BAD else []
        )
        if name in BAD:
            fast = marks["fresh"]["samples"][name]["2/1/9/0"]
            late = marks["fresh"]["samples"][name]["2/1/9/3"]
            assert fast["issues"] == [[56, 11], [82, 16]]
            assert late["issues"] == [[56, 11], [87, 19]]
            assert fast["readings"] == late["readings"] == [[67, 16], [81, 16]]
        print(
            name,
            "no common directed 2→1 value"
            if nesting
            else "two equal-volume charts at the same caller scales",
        )
    assert counts == {"fresh": 384, "notch": 184} and tested == 48
    assert min(h for kind, h in ceilings) == 1 and max(h for kind, h in ceilings) == 11
    s = Q(427, 656)
    assert Q(4, 5) ** 2 < s < Q(13, 16) ** 2

    def volume_squared(side):
        return side**4 * (3 * s - side**2) / 144

    assert volume_squared(Q(1)) == volume_squared(Q(5, 4)) > 0
    assert Q(5, 4) ** 2 == Q(25, 16)
    print(
        "568 propagation-time envelopes in each caller's clock convention; 48 incompatible affine clock comparisons; six dual geometry certificates."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
