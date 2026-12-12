"""A necessary diversity comparison for isolated, disconnected daughter reports."""

import argparse
from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import combinations, product
import json
import networkx as nx
from . import search
from ..work_record.energy_reference.check import energy_lines, BOTTOM


def classify(g, patterns, positive, pool=False):
    # Keep the positive preparation's lower spectator as a resolved report.
    # An upper spectator contributes zero, so all its locations may be pooled.
    banks = defaultdict(lambda: defaultdict(list))
    n = 7 if positive else 8
    for z, lower in patterns:
        for j in lower if positive else (-1,):
            banks[-1 if pool else j][frozenset(z + lower) - {j}].append((set(z), j))
    results = []
    for probe, bank in banks.items():
        possible = set().union(*(z for rows in bank.values() for z, _ in rows))
        candidates = set()
        for x, y in combinations(bank, 2):
            u = x | y
            if len(u) == 9:
                candidates.add(u)
            if len(u) == 8 and n == 7:
                candidates.update(u | {j} for j in possible - u)
        for u in candidates:
            zs = [
                z
                for s in combinations(u, n)
                for z, j in bank.get(frozenset(s), ())
                if j not in u
            ]
            if zs and set.union(*zs) == u and not set.intersection(*zs):
                results.append(
                    dict(
                        probe=probe,
                        sites=sorted(u),
                        terms=len(zs),
                        pieces=nx.number_connected_components(g.subgraph(u)),
                    )
                )
    return sorted(results, key=lambda x: (x["sites"], x["probe"]))


def sharp(g, rows, positive, sites):
    tri = {tuple(sorted([j, k, v])) for j in g for k, v in combinations(g[j], 2)}
    counts = Counter()
    example = None
    for i, Y in enumerate(rows):
        flags = set()
        for y in Y:
            z, lower = map(set, y)
            if z - set(sites[:9]):
                flags.add("colour_moved")
            ups = [e for e in tri if len(set(e) & z) == 2 and not set(e) & lower]
            dwn = [e for e in tri if len(set(e) & z) == 2 and len(set(e) & lower) == 1]
            for a, b, c in product(ups if positive else dwn, dwn, ups):
                u = set(a + b + c)
                if len(u) != 9:
                    continue
                n = nx.number_connected_components(g.subgraph(u))
                if n > 1:
                    flags.add("split")
                if n == 3:
                    flags.add("three")
                    outside = (lower - u) if positive else set(g) - u
                    isolated = outside - set().union(*(set(g[x]) for x in u))
                    if example is None and z - set(sites[:9]):
                        probe = min(isolated or outside)
                        example = dict(
                            input_index=i,
                            groups=[list(e) for e in [a, b, c]],
                            probe=probe,
                            charges=list(map(list, y)),
                        )
        counts.update(flags)
    assert example
    return dict(words=dict(sorted(counts.items())), example=example)


def analyse(m, r, positive, hits):
    g = m.graph
    words = [row["q"] for row in r["rows"]]
    assert words == list(map(list, search.work.sharp_words(positive)))
    s = r["sites"]
    assert len(words) == 81 and nx.is_connected(g.subgraph(s[:9]))
    assert all(sum(q[i] != 1 for q in words) == 27 for i in range(9))
    for i, j in combinations(range(9), 2):
        assert sum(q[i] != 1 and q[j] != 1 for q in words) == (
            0 if i // 3 == j // 3 else 9
        )
    gs = [F(row["gradient"]) for row in r["rows"]]
    assert all(m.work(y) == v for group, v in zip(hits, gs, strict=True) for y in group)
    assert max(gs) < BOTTOM and len(set(gs)) == 81
    tail = F(r["residual_radius"]) ** 2 / (18 * BOTTOM)
    patterns = set(y for group in hits for y in group)
    full = classify(g, patterns, positive)
    assert all(a["pieces"] == 1 for a in full) and any(
        a["sites"] == sorted(s[:9]) and a["terms"] == 81 for a in full
    )
    pooled = classify(g, patterns, positive, True) if positive else full
    # Even unresolved positive companions allow at most one weak in these four.
    witnesses = []
    for a in pooled:
        if a["pieces"] == 1:
            continue
        u = set(a["sites"])
        weak = [
            u - set(z)
            for z, lower in patterns
            if set(z) <= u and len(set(lower) - u) == 1
        ]
        assert len(weak) == a["terms"]
        four = next(
            t
            for t in combinations(sorted(u), 4)
            if all(len(w.intersection(t)) <= 1 for w in weak)
        )
        witnesses.append(dict(sites=sorted(u), four=list(four)))
    edge = r["unread_swap"]["edge"]
    end = [sum(edge) - i if i in edge else i for i in s]
    assert not nx.is_connected(g.subgraph(end[:9]))
    after = (
        sum(
            m.work(tuple(tuple(a for a, x in zip(end, q) if x == v) for v in (1, -3)))
            for q in words
        )
        / 81
    )
    assert after == F(r["unread_swap"]["gradient_lower"]) > F(r["release"])

    def upper(x):
        return -((-(10**10) * x) // 1)

    return dict(
        max_gradient=str(max(gs)),
        prices=len(set(gs)),
        charge_patterns=len(patterns),
        retain_both=full,
        pooled_disconnected=witnesses,
        pooled_at_30_percent_upper_in_1e10=upper(tail * 10)
        if witnesses
        else upper(tail * 10 / 3),
        tail_upper_in_1e10=upper(tail),
        split_at_30_percent_upper_in_1e10=upper(tail * 10 / 3),
        sharp=sharp(g, hits, positive, s),
        booked_swap=dict(
            edge=edge, release=str(r["release"]), final_gradient=str(after)
        ),
    )


def run(archive=False):
    d, g = search.work.source(archive)
    m = search.work.Meter(g)
    _, digest = energy_lines(g, m)
    configs = list(search.shots(d))
    n, k, hits = search.compare(m, configs)
    out = dict(
        release=d["release"],
        manifest_sha256=search.work.MANIFEST,
        source_sha256=search.work.HASH,
        lines_sha256=digest,
        quiet_swap_columns=search.work.kernel(),
        first_quantum_lower=str(BOTTOM),
        denominator=18 * m.den,
        tags=n,
        modular_hits=k,
        distinct_prices=len(set(m.work(q) for q in configs)),
    )
    for p, key in enumerate(("neutral", "positive")):
        out[key] = analyse(m, d[key], p, hits[81 * p : 81 * (p + 1)])
    return out


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", action="store_true")
    parser.add_argument("--write", action="store_true")
    opt = parser.parse_args()
    result = run(opt.archive)
    path = search.HERE / "receipt.json"
    if opt.write:
        path.write_text(json.dumps(result, indent=2) + "\n")
    assert result == json.loads(path.read_text())
    print("Verified", result["distinct_prices"], "source energies.")
