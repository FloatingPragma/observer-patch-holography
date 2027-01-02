"""Date passive signals from two or three outgoing stamps. See THREE_STAMPS.md."""

from collections import Counter, defaultdict
from hashlib import sha256
from fractions import Fraction
from pathlib import Path
from runpy import run_path

DC = run_path(str(Path(__file__).with_name("dispatch_clock.py")))
T = DC["T"]
K, L, R, X, Y, D = 4025, 4224, 4228, 4433, 4437, 4646
INSIDE = {X, Y, D, 4642, 4650}
PANEL = INSIDE | {L, R}
TRUNK = [(L, X), (X, D), (D, Y), (Y, R)]
TREE = TRUNK + [(X, 4642), (Y, 4650)]


def calibrate(graph, runs):
    # One priority. No blank, doubly loaded or reordered local test.
    fit = DC["Comparison"]()
    for site in (4230, 4650):
        [posts] = [p for n, a, p in runs if n == 60 and a == [site]]
        w = T["B"]["unpack"](posts)
        book = DC["signed"](graph, {u: w[u] for u in PANEL})
        edges, _ = DC["extract"]((site,), graph[0], book, w)
        for row in DC["equations"]((site,), edges):
            fit.require(row)
    assert sum(k[0] == "leg" for k in fit.basis) == 7
    leg = DC["leg"]
    for i, j in TREE:
        assert fit.date(DC["add"](leg(i, j), leg(j, i))) == 1
    assert fit.date(DC["add"](*(leg(i, j) for i, j in TRUNK))) == 2
    # Verify a representative only after proving the invariants.
    for i, j in TREE:
        for u, v in ((i, j), (j, i)):
            fit.require(DC["add"](leg(u, v), {"pilot": Fraction(-1, 2)}))


def stamp_reader(graph, w):
    # Only a listener's pilot receipts and departures are used to answer a query.
    def read(u, v, ordinal):
        pilots = 0
        for b in w[u]:
            op = b % 8
            if op >= 3:
                pilots += graph[1][u][op - 3] == K
            elif graph[0][u][op] == v:
                ordinal -= 1
                if not ordinal:
                    return pilots
        raise AssertionError("missing departure")

    return read


def panel(graph, w, marks):
    assert set(w) == INSIDE
    book = DC["signed"](graph, w)
    edges, _ = DC["extract"]((), graph[0], book, w)
    adj = defaultdict(list)
    for u, i, v, j in edges:
        adj[u, i].append(((v, j), 1))
        adj[v, j].append(((u, i), -1))
    starts = {}
    for u, v in ((L, X), (R, Y)):
        n = 0
        for j, block in enumerate(T["intake"](book[v]), 1):
            for i in block:
                if book[v][i - 1] == u:
                    n += 1
                    if j > 1 or i == block[-1]:
                        starts[u, v, n] = v, j
    targets = []
    for u, v in DC["OUTSIDE"]:
        blocks = T["intake"](book[u])
        for bit in marks:
            # Read the reporting relay's first marked departure on this door.
            p = next(
                (
                    i
                    for i, b in enumerate(w[u], 1)
                    if book[u][i - 1] == -v and b >> 3 & bit
                ),
                None,
            )
            if p is None:
                targets.append(None)
            else:
                j = sum(g[-1] < p for g in blocks)
                assert j
                targets.append((u, j))
    return adj, starts, targets


def dates(network, stamps):
    adj, starts, targets = network
    # Half turns in a representative. Follow the receipt matches in either direction.
    todo = [(starts[q], 2 * t + 1) for q, t in stamps.items()]
    seen = {}
    while todo:
        event, t = todo.pop()
        if event in seen:
            assert seen[event] == t
            continue
        seen[event] = t
        todo.extend((v, t + delta) for v, delta in adj[event])
    for u in INSIDE:
        times = sorted((j, t) for (v, j), t in seen.items() if u == v)
        assert all(a < b for (_, a), (_, b) in zip(times, times[1:]))
    assert all(seen[t] % 2 for t in targets if t in seen)
    return [((seen[t] + 1) // 2 if t in seen else None) for t in targets], seen


def choose(net):
    # Choose from the internal matches alone, before reading a pilot stamp.
    candidates = {}
    for q in net[1]:
        reach, _ = dates(net, {q: 0})
        hits = tuple(i for i, t in enumerate(reach) if t is not None)
        if hits and all(reach[i] > 0 for i in hits):
            same_side = any((L, R)[i // 2] == q[0] for i in hits)
            candidates.setdefault(hits, []).append((not same_side, q[2], q))
    return [min(options)[-1] for options in candidates.values()]


def observe(graph, w, marks):
    signed = DC["signed"](graph, w)
    out = []
    for u, v in DC["OUTSIDE"]:
        groups = T["intake"](signed[v])
        assert all(sum(signed[v][i - 1] == K for i in g) == 1 for g in groups)
        for bit in marks:
            out.append(
                next(
                    (
                        j
                        for j, g in enumerate(groups, 1)
                        if any(
                            signed[v][i - 1] == u and w[v][i - 1] >> 3 & bit for i in g
                        )
                    ),
                    None,
                )
            )
    return out


def trials(raw, extra, rev):
    for n, arm, p in raw[rev][5]:
        if n == 60 and arm not in ([4230], [4650]):
            yield 474962, arm, p, (8, 16)
    for n, arm, p, _ in extra[rev][5]:
        assert n == 60
        yield 474962, arm, p, (8, 16)
    for name, placement, marks in [
        ("two_orders", 571332, (8, 16)),
        ("fixed_suppliers", 533557, (2, 16)),
    ]:
        path = Path(__file__).with_name(name + ".py")
        data = T["B"]["data"](
            path.with_suffix(".json.bz2"), run_path(str(path))["DIGEST"]
        )
        r = data[rev]
        assert r[:3] == [placement, False, bool(rev)]
        for n, arm, p, _ in r[5]:
            if n == 90 and len(arm) <= 2:
                yield placement, arm, p, marks


def inside_order(net, read):
    # Dates here are in half turns. The two strict gaps each contain just
    # one integral listener date after adding the remaining contacts.
    stamps = {q: read(*q) for q in ((L, X, 13), (R, Y, 12), (R, Y, 16))}
    assert list(stamps.values()) == [25, 22, 28]
    out, h = dates(net, stamps)
    adj, _, targets = net
    assert targets == [(X, 23), (X, 23), (Y, 19), (Y, 22)]
    assert out == [None, None, None, 30]
    path = [(X, 22), (D, 20), (Y, 22), (D, 21), (X, 24)]
    assert all((v, 1) in adj[u] for u, v in zip(path, path[1:]))
    assert ((Y, 19), 1) in adj[D, 17]
    for i, (u, j, steps) in enumerate(((X, 23, 1), (X, 23, 1), (D, 17, 2))):
        lo = h[u, j - 1] + steps
        hi = h[u, j + 1] + steps
        assert (lo, hi) == ((58, 62) if i < 2 else (52, 56))
        [out[i]] = [t // 2 for t in range(lo + 1, hi) if t % 2 == 0]
    return stamps, out


def extension(graphs):
    acq = run_path(str(Path(__file__).with_name("acquire_three_stamps.py")))
    assert (
        sha256(acq["FILE"].with_name("THREE_STAMPS_PLAN.md").read_bytes()).hexdigest()
        == acq["PLAN"]
    )
    raw = T["B"]["data"](
        acq["FILE"], "2b5f7e8b0732b378f028dc5f418f00574a4d16fc1fce566f13beb9e29ab3aebb"
    )
    old = run_path(str(Path(__file__).with_name("two_orders.py")))
    earlier = T["B"]["data"](old["A"]["FILE"], old["DIGEST"])
    _, links, hand, _, vacancies, menu, _ = acq["A"]["R"]["A"]["load"]()
    saved = {}
    nineties = {}
    for k, (record, original) in enumerate(zip(raw, earlier, strict=True)):
        _, mute, rev, sites, pre, tests = record
        assert record[:5] == original[:5]
        assert (mute, rev) == (k >= 2, bool(k % 2))
        g = graphs[int(rev)]
        assert links == g[0]
        bits = dict(zip(sites, [1, 2, 4, 8, 0 if mute else 16], strict=True))
        base = {u: [int(u not in vacancies), hand[u], bits.get(u, 0)] for u in links}
        lane = 0
        grants = [menu["low"]] + [Counter(x) for x in acq["A"]["R"]["common"]()]
        for grant, log in zip(grants, pre, strict=True):
            _, _, lane = DC["LONG"]["replay"](links, g[1], base, grant, log, lane)
        for (n, arm, posts), s in zip(tests, (4650, 4646), strict=True):
            assert (n, arm) == (108, [s]) and base[s][0] == 0
            state = {u: x.copy() for u, x in base.items()}
            state[s][0] = 1
            w, _, _ = DC["LONG"]["replay"](links, g[1], state, {K: n}, posts, 1, 72)
            assert sum(x % 8 < 3 for x in w[K]) == 108
            [p] = [p for m, a, p, _ in original[5] if a == arm and m == n]
            prefix = T["B"]["unpack"](p)
            assert all(w[u].startswith(row) for u, row in prefix.items())
            erased = {u: bytes(x & 127 for x in row) for u, row in w.items()}
            assert erased == saved.setdefault((s, rev), erased)
            if mute:
                assert all(all(x < 128 for x in row) for row in w.values())
                assert observe(g, w, (8, 16))[1::2] == [None, None]
                continue
            net = panel(g, {u: w[u] for u in INSIDE}, (8, 16))
            read = stamp_reader(g, w)
            if s == 4650:
                old_book = DC["signed"](g, prefix)
                group = T["intake"](old_book[X])[-1]
                assert group[-1] == len(old_book[X])
                assert any(old_book[X][i - 1] == L for i in group)
                assert any(b & 128 for b in prefix[X])
                assert -next(p for p in reversed(old_book[X]) if p < 0) == D
                assert g[0][X][(g[0][X].index(D) + 1) % 3] == L
                assert observe(g, prefix, (8, 16))[1] is None
                assert stamp_reader(g, prefix)(L, X, 16) == 30
                assert old_book[X].count(L) == 16
                stamps = {q: read(*q) for q in choose(net)}
                out, _ = dates(net, stamps)
                assert out == [27, 31, 30, 28] and stamps[L, X, 16] == 30
                assert DC["signed"](g, w)[X][len(prefix[X])] == -L
            else:
                old_book = DC["signed"](g, prefix)
                assert len(T["intake"](old_book[X])) == 24
                assert (
                    T["intake"](old_book[X])[-1]
                    == T["intake"](DC["signed"](g, w)[X])[23]
                )
                stamps, out = inside_order(net, read)
                assert out == [30, 30, 27, 30]
            assert all(
                t not in (out[:2] if u == L else out[2:])
                for (u, _, _), t in stamps.items()
            )
            assert out == observe(g, w, (8, 16))
            nineties[rev, s] = observe(g, prefix, (8, 16))
            DC["witness"](g, DC["signed"](g, w))
    assert len(saved) == 4
    print("36 triples: 4224 hears the new mark at 31. Both bracketing tests pass.")
    return nineties


def check():
    if not __debug__:
        raise SystemExit("Enable assertions.")
    long, aux = DC["LONG"], DC["AUX"]
    raw = T["B"]["data"](long["A"]["FILE"], long["DIGEST"])
    extra = T["B"]["data"](aux["LOCAL"], DC["LOCAL_DIGEST"])
    graphs = {int(r): g for r, g, _, _ in T["B"]["preparations"]()}
    calibrate(graphs[0], raw[0][5])
    nineties = extension(graphs)
    summary = {}
    for rev, graph in graphs.items():
        counts = defaultdict(int)
        for placement, arm, posts, marks in trials(raw, extra, rev):
            w = T["B"]["unpack"](posts)
            net = panel(graph, {u: w[u] for u in INSIDE}, marks)
            queries = choose(net)
            read = stamp_reader(graph, w)
            stamps = {q: read(*q) for q in queries}
            result, seen = dates(net, stamps)
            # Open the two incoming lists only now.
            actual = observe(graph, w, marks)
            DC["witness"](graph, DC["signed"](graph, w))
            assert all(
                t not in (actual[:2] if u == L else actual[2:])
                for (u, _, _), t in stamps.items()
            )
            for i, (answer, t) in enumerate(zip(result, actual, strict=True)):
                if t is None:
                    assert net[2][i] is None and answer is None
                    counts["absent"] += 1
                elif answer is None:
                    assert placement == 571332 and arm == [4646] and i in (0, 1, 2)
                    counts["no anchor"] += 1
                else:
                    assert t == answer
                    counts[placement] += 1
            if placement == 571332:
                assert nineties[rev, arm[0]] == actual
            if not arm:
                assert [
                    seen[D, 6] - seen[D, 2],
                    seen[D, 8] - seen[D, 6],
                    seen[Y, 12] - seen[Y, 11],
                ] == [10, 6, 2]
                assert result == [10, 14, 9, 18]
                assert stamps == {(L, X, 3): 7, (L, X, 6): 12, (R, Y, 8): 15}
            if placement == 474962 and arm == [4646]:
                assert result == [11] * 4 and stamps == {(L, X, 4): 9}
            for q in stamps:
                other = {k: v for k, v in stamps.items() if k != q}
                assert dates(net, other)[0].count(None) > result.count(None)
            key = (placement, tuple(arm))
            answers = (stamps, result, actual)
            assert answers == summary.setdefault(key, answers)
        assert counts == {474962: 40, 533557: 8, 571332: 4, "absent": 1, "no anchor": 3}
    for key, (stamps, result, actual) in summary.items():
        print(key, stamps, result, actual)
    print("Each priority: 52 of 55 dated, three unresolved, one absent.")
    return summary


if __name__ == "__main__":
    check()
