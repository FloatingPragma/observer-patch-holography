"""Within-purchase comparisons of clock rates by matched payment paths."""

from collections import Counter, defaultdict
from gzip import compress, decompress
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
DIAL = HERE.parent
BOOK = run_path(str(DIAL / "returns/check.py"))
FORK = run_path(str(DIAL / "fork/check.py"))
add = BOOK["add"]
HOLD = {4, 110, 186}
# Gap count, initially free, extra ranks (67, 3), held 4, held 110.
EXPECTED = {
    "A": (3616, 713, 95, 1, 10, 39),
    "0": (3629, 629, 92, 2, 9, 27),
    "5": (3618, 620, 95, 0, 10, 28),
    "14": (3626, 577, 91, 2, 10, 31),
    "B": (3586, 687, 92, 1, 9, 36),
}


def reports(edges, stops, source):
    """Retain every route length, including messages overwritten by later ones."""
    adj = defaultdict(list)
    for a, b in edges:
        adj[a].append(b)
    live = {a: a[1] for a in stops if a[0] == source}
    pairs, sample = {}, {}
    for depth in range(1, len(stops) + 1):
        following = {}
        for a, mark in live.items():
            for b in adj[a]:
                assert following.setdefault(b, mark) == mark
        if not following:
            return pairs, sample
        live = following
        if depth == 21:
            sample = live.copy()
        last = {}
        for u, j in sorted(live):
            if u in last and u != source:
                i = last[u]
                x, y = live[u, i], live[u, j]
                assert x < y
                previous = pairs.setdefault((u, i, j), (depth, x, y))
                assert previous[0] <= depth
            last[u] = j
    raise AssertionError("cycle in the matched payments")


def middle(edges, iv):
    """Every possible source at 280, including nonadjacent source stops."""
    pred = defaultdict(list)
    for a, b in edges:
        pred[b].append(a)
    layer = [{(280, i)} for i in (2, 3, 4)]
    seen, fixed = defaultdict(set), defaultdict(set)
    while any(layer):
        layer = [{a for b in part for a in pred[b]} for part in layer]
        for i, j in ((0, 1), (0, 2), (1, 2)):
            first = dict(layer[i])
            assert len(first) == len(layer[i])
            for u, y in layer[j]:
                if u == 280 or u not in first:
                    continue
                seen[i, j].add(u)
                if iv(u, first[u], y) is not None:
                    fixed[i, j].add(u)
    return [(len(seen[p]), len(fixed[p])) for p in ((0, 1), (0, 2), (1, 2))]


def apply_rates(source, pairs, readers, iv, extend, span):
    """One unknown rate per receiver of this source, separate offsets allowed."""
    # Freeze every source reading before testing any receiver of this stage.
    eligible = []
    for (u, i, j), (depth, x, y) in pairs.items():
        if u not in readers:
            continue
        n = iv(source, x, y)
        assert n is not None and n > 0
        eligible.append((u, i, j, depth, x, y, n))
    first = {}
    independent = []
    for item in eligible:
        u, i, j, depth, x, y, n = item
        if u not in first:
            first[u] = item
            continue
        _, p, q, _, _, _, m = first[u]
        # Compare the two local intervals after eliminating the unknown rate.
        # Check the equal-price witness independently before taking residuals.
        if iv(u, i, j) == n and iv(u, p, q) == m:
            continue
        row = add(span(u, i, j), span(u, p, q), -n, m)
        assert sum(row.values()) == 0
        if extend(row):
            independent.append([source, first[u], item])
    return independent


def control(panel, key, latest, reverse, opening, pairs, reference, original):
    # Recheck the native reports and the three deliveries of marks from 172.
    registered = {p: rows[key] for p, rows in pairs.items()}
    _, marks = BOOK["reports"](panel, opening, registered, reverse)
    assert [m[67] for m in marks[2:]] == latest
    if key == "A":
        assert marks[13][172] == 29
    if key == "14":
        assert marks[14][172] == 28
    if key not in ("A", "B"):
        return

    # Count receipts in the entire causal past, including the opening.
    native = run_path(str(DIAL / "marks/check.py"))
    full, pred = native["books"](reference, original, opening, reverse, key)
    if key == "A":
        u, (a, b, c, d) = 23, (87, 88, 105, 106)
        bigger, smaller = {23: 1, 40: 3, 65: 1}, {23: 1, 40: 2, 65: 1}
    else:
        u, (a, b, c, d) = 14, (245, 246, 254, 255)
        bigger, smaller = {14: 1, 29: 3, 7: 1, 16: 1}, {14: 1, 29: 2, 16: 1}

    credits = [(u, i) for i, (inc, _) in enumerate(full[u]) if inc]

    def past(n):
        return BOOK["TEST"]["R"]["reached"](pred, credits[n - 1])

    def learned(i, j):
        return Counter(v for v, t in past(j) - past(i) if full[v][t][0])

    assert learned(a, b) == bigger and learned(c, d) == smaller
    assert Counter(bigger) > Counter(smaller)


def old_only(panel, key, latest, withhold_233=False):
    pred, succ, rc, raw, _ = BOOK["EDGE"]["expanded"](panel)
    at = {a: k for k, a in rc.items()}
    edges = sorted((at[a], at[b]) for a, b in raw)
    assert len(at) == len(rc)
    gaps = FORK["gaps_for"](rc)
    counts = Counter(u for u, _, _ in gaps)
    assert len({u for u, _ in rc}) == 207
    assert len(counts) == (183 if key in ("A", "B") else 184)
    assert list(counts.values()).count(1) == 12
    path, roots = BOOK["CLOSE"]["forest"](raw, {})
    assert set(path) == set(at) and len(set(roots.values())) == 1
    iv, _, _, extend = FORK["quotient"](edges)

    def span(u, i, j):
        return add(path[rc[u, j]], path[rc[u, i]], -1)

    n, free, rank1, rank2, four, long_wait = EXPECTED[key]
    assert len(gaps) == n
    assert sum(iv(*g) is None for g in gaps) == free
    assert iv(4, 10, 11) is None
    assert iv(186, 4, 5) == 5 and iv(186, 7, 8) == 1
    if key in ("A", "B"):
        assert iv(233, 3, 4) is None
    assert all(iv(*g) for g in gaps if g[0] == 67)
    if key in ("A", "B") and not withhold_233:
        u, a, c = (23, 87, 105) if key == "A" else (14, 245, 254)
        assert iv(u, a, a + 1) == 1 and iv(u, c, c + 1) == 2
        # The same depth-21 marks allow different durations even if all
        # reciprocal round costs are fixed. Try both strict perturbations.
        swap = {(1, 4): 1, (4, 1): -1}
        BOOK["CLOSE"]["fit"](pred, succ, raw, path, roots, swap)
        assert sum(v * swap.get(k, 0) for k, v in span(4, 10, 11).items()) == -1
        witness = middle(edges, iv)
        assert witness == (
            [(92, 89), (33, 0), (32, 0)] if key == "A" else [(89, 86), (33, 0), (31, 0)]
        )
        # Change only the date of 280[3]. Preserve the other dates and R.
        shift = {(231, 280): 1, (280, 233): -1}
        for a, b in edges:
            assert shift.get((a[0], b[0]), 0) == int(b == (280, 3)) - int(a == (280, 3))
        BOOK["CLOSE"]["fit"](pred, succ, raw, path, roots, shift)
    else:
        BOOK["CLOSE"]["fit"](pred, succ, raw, path, roots, signs=(0,))

    rep, sample = reports(edges, rc, 67)
    # The later comparison at the three receivers does not constrain the fit.
    train = set(counts) - HOLD
    if withhold_233:
        train.remove(233)
    first = apply_rates(67, rep, train, iv, extend, span)
    assert all(iv(*g) for g in gaps if g[0] == 3)
    follow, _ = reports(edges, rc, 3)
    second = apply_rates(3, follow, {280, 321}, iv, extend, span)
    assert len(first) == rank1 - int(withhold_233) and len(second) == rank2
    remaining = [g for g in gaps if iv(*g) is None]
    unresolved = {g for g in remaining if counts[g[0]] > 1}
    if withhold_233:
        assert unresolved == {(233, 3, 4), (233, 4, 5)}
        assert iv(233, 3, 5) == 10
        return
    assert not unresolved
    assert {u for u, _, _ in remaining} == {192, 284, 376, 378} | (
        {321} if key in ("A", "B") else set()
    )
    assert iv(4, 10, 11) == four and iv(4, 7, 8) == 1
    assert iv(110, 28, 29) == long_wait and iv(110, 21, 22) == 1
    assert iv(233, 3, 4) == (5 if key in ("0", "14") else 6)
    assert iv(233, 4, 5) == (3 if key in ("5", "14") else 4)
    # At 186 use the same 21 handoffs in every preparation, independent of
    # the observer's usual retained mark. At 4 compare the entire held gap.
    stops = [(186, i) for i in (4, 5, 7, 8)] + [(4, i) for i in (10, 11)]
    a, b, c, d, x, y = [sample[s] for s in stops]
    assert (a, b) == (62, 72)
    assert (c, d) == ((95, 97) if key == "B" else (94, 95))
    assert (x, y) == (98, 99 + four)
    assert (iv(67, a, b), iv(67, c, d), iv(67, x, y)) == (5, 1, four)
    assert len(latest) == 13
    assert (latest[7 - 3] == latest[8 - 3]) == (key != "B")
    return {
        "basis": first + second,
        "intervals": [[*g, iv(*g)] for g in gaps],
        "held": [a, b, c, d, x, y],
    }


def check(write=False):
    assert __debug__
    prior = BOOK["READ"]["archive"](
        "marks", "d73dbb50af4aaab50411071d5dc321ef5cb6943ebb35a9089dc849e9f781186b"
    )
    pairs = BOOK["archive"](
        "pairs.json", "fd6e8cd365c0301022df811c2b5970a2e1d51619da6393420245aec57f95558e"
    )
    initial = BOOK["archive"](
        "../marks/records.json.gz",
        "b58efe652eb17cc26bb86dfa70ba63d88122272a84db4086db84bdef3cfd852e",
    )
    panels = list(BOOK["TEST"]["R"]["H"]["panels"]())
    refs = {"A": panels[2], "B": panels[3]}
    refs.update({str(k): p for k, p in BOOK["TEST"]["extra"](panels[2])})
    archive = {}
    for mode in ("0", "1"):
        for key in EXPECTED:
            panel = BOOK["READ"]["panel"](prior[mode][key], refs[key], mode == "1", key)
            latest = pairs[mode]["186-67"][key]["186"]
            opening = initial[mode]["opening"]["B" if key == "B" else "A"]
            control(
                panel,
                key,
                latest,
                mode == "1",
                opening,
                pairs[mode],
                refs[key],
                prior[mode][key],
            )
            result = old_only(panel, key, latest)
            if key in ("A", "B"):
                old_only(panel, key, latest, True)
            assert archive.setdefault(key, result) == result
            print(key, mode, len(result["basis"]), result["held"], flush=True)
    record = json.dumps(archive, separators=(",", ":")).encode()
    file = HERE / "rates.json.gz"
    if write:
        file.write_bytes(compress(record, mtime=0))
    assert decompress(file.read_bytes()) == record


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check(sys.argv[1:] == ["--write"])
