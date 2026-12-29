"""Can one available payment move both localized changes to two new sites?"""

from collections import Counter
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
PAIR = run_path(str(HERE / "read.py"))
CHARGE = HERE.parents[2] / "charge"
FLOW = run_path(str(CHARGE / "transfer/second/extension/reunion.py"))
B, T, D, peers, load = (PAIR[k] for k in ("B", "T", "D", "peers", "load"))


def measured(q):
    """Only fix doors actually used up to and including D's first receipt."""
    db = load(HERE / "books.json.gz")
    results = []
    for turn in (1, -1):
        key = f"{turn}/flight"
        case = db["cases"][key]
        words = db["prefixes"][key] + bytes(sum(case["steps"][:2], [])).hex()
        route = PAIR["BASE"]["decode_prefix"](words, 1940)
        assert route[-4:] == [B, T, B, D]
        ready, ledger = {}, Counter()
        for u, v in zip(route, route[1:]):
            k = peers(u).index(v)
            assert ready.get(u, k) == k
            ready[u] = (k + 1) % 3
            ledger[u] -= q.get(v, 0)
            ledger[v] += q.get(v, 0)
        assert PAIR["nonzero"](ledger) == {T: 1, D: 2}
        assert D not in ready
        assert PAIR["panel"](case["cuts"][2])[D][0] == 2
        results.append(ready)
    return results


def masks(graph, q, ready, initial):
    """Use all local rows. Classify by final residue instead of a fixed destination."""
    out = []
    for i, u in enumerate(graph.sites):
        assert peers(u) == tuple(FLOW["contacts"](u))
        near = tuple(q.get(v, 0) if FLOW["working"](v) else None for v in peers(u))
        parts = [0, 0, 0]
        k = 0
        for end in (0, 1):
            for row, _ in FLOW["rows"](
                i == graph.root,
                end,
                2,
                q.get(u, 0),
                near,
                graph.cap,
                ready.get(u),
                True,
            ):
                gain = q.get(u, 0) * sum(b for _, b in row)
                loss = sum(a * (x or 0) for (a, _), x in zip(row, near))
                parts[(initial.get(u, 0) + gain - loss) % 3] |= 1 << k
                k += 1
            if not end:
                assert (1 << k) - 1 == graph.normal[i]
        assert sum(parts) == graph.normal[i] | graph.final[i]
        out.append(parts)
    return out


def control(q, ready):
    # The preceding cut had one available payment at T and the signs at T and B.
    hand = ready.copy()
    hand.pop(T)
    hand[B] = peers(B).index(D)
    graph = FLOW["Counts"](T, q, 2, hand)
    parts = masks(graph, q, hand, {T: 1, B: 2})

    def accepts(edges, final):
        counts = Counter(edges)
        sites = graph.sites
        domains = graph.normal.copy()
        domains[sites.index(D)] = graph.final[sites.index(D)]
        for i, u in enumerate(sites):
            domains[i] &= parts[i][final.get(u, 0)] & graph.by_cap[-1][i]
            for j, _ in graph.links[i]:
                v = sites[j]
                domains[i] &= graph.slots[i, j].get((counts[u, v], counts[v, u]), 0)
        return graph.possible(domains, range(len(sites)))

    edges = [(T, B), (B, D)]
    assert accepts(edges, {T: 1, D: 2})
    assert not accepts(edges[:1], {T: 1, D: 2})
    assert not accepts(edges, {D: 1, T: 2})


def survives(graph, parts, eligible, domains, sign=1):
    """Split the possible locations of one sign. Exclude it on the other half."""
    choices = [i for i in eligible if domains[i] & parts[i][sign]]
    if not choices:
        return False
    if len(choices) == 1:
        i = choices[0]
        domains[i] &= parts[i][sign]
        if sign == 2:
            return graph.possible(domains, [i])
        return graph.prune(domains, [i]) and survives(
            graph, parts, eligible, domains, 2
        )
    mid = len(choices) // 2
    for exclude in (choices[:mid], choices[mid:]):
        branch = domains.copy()
        for i in exclude:
            branch[i] &= ~parts[i][sign]
        if graph.prune(branch, exclude) and survives(
            graph, parts, eligible, branch, sign
        ):
            return True
    return False


def main():
    PAIR["main"]()
    q, _ = FLOW["prior"]["calibrate"](load(CHARGE / "books.json.gz"))
    assert q[T] == 1 and q[D] == 2 and all(u % 2 == 0 for u in q)
    assert all(FLOW["working"](v) and v not in q for v in peers(D))
    ready, other = measured(q)
    control(q, ready)
    print(
        "T to B to D accepted. Losing the final payment or swapping signs fails.",
        flush=True,
    )
    graph = FLOW["Counts"](D, q, 2, ready)
    assert all(ready.get(u) == other.get(u) for u in graph.sites)
    parts = masks(graph, q, ready, {T: 1, D: 2})
    eligible = {i for i, u in enumerate(graph.sites) if u in graph.targets - {T, D}}
    assert (len(q), len(eligible), len(graph.sites), graph.cap) == (36, 83, 148, 12)
    # The first occurrence must end in a payment with nonzero recipient weight.
    for endpoint in sorted(q):
        j = graph.sites.index(endpoint)
        domains = graph.normal.copy()
        domains[j] = graph.final[j]
        for i in range(len(domains)):
            domains[i] &= graph.by_cap[-1][i]
            if i not in eligible:
                domains[i] &= parts[i][0]
        if graph.prune(domains, range(len(domains))):
            assert not survives(graph, parts, eligible, domains), endpoint
    print(
        "No clean relocation on either guide. 36 possible last writers and 83 × 82 ordered pairs."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
