"""Classify sharp histories with exact currents and an all-wait field work bound."""

from collections import Counter, deque
from fractions import Fraction as F
from itertools import combinations, product

import networkx as nx

from ....electric import CHARGE_THIRDS, repair_terms, swap_term
from ..released_field.complete_sphere import require


def sharp_words(s):
    """One weak stock in each triple, minority weak in one group."""
    for slots in product(range(3), repeat=3):
        for minority in range(3):
            q = [1] * 9 + [-3 * s]
            for k, slot in enumerate(slots):
                q[k * 3 + slot] = -3 * (s if k == minority else 1 - s)
            require(sum(q) == 0 and q.count(1) == 6 and q.count(-3) == 2, "inventory")
            yield tuple(q)


def kernel():
    for a, b in product(range(6), repeat=2):
        old = F(2, 7)
        (r,) = repair_terms(a, b, old)
        require((r.left, r.right, r.flux, r.amplitude) == (a, b, old, 1), "quiet")
        t = swap_term(a, b, old)
        require(
            (t.left, t.right, t.flux - old, t.amplitude)
            == (b, a, CHARGE_THIRDS[b] - CHARGE_THIRDS[a], 1),
            "exchange",
        )
    return 36


def trace(sites, q, path, g):
    tag = dict.fromkeys(g)
    tag.update({x: i for i, x in enumerate(sites)})
    delta = {}
    for a, b in path:
        require(g.has_edge(a, b), "unenrolled swap")
        qa, qb = (0 if tag[x] is None else q[tag[x]] for x in (a, b))
        code = {-3: 5, 0: 4, 1: 1}
        term = swap_term(
            *(0 if tag[x] is None else code[v] for x, v in ((a, qa), (b, qb)))
        )
        require(term.flux == qb - qa, "wrong native current")
        sign = 1 if a < b else -1
        e = tuple(sorted((a, b)))
        delta[e] = delta.get(e, 0) + sign * term.flux
        tag[a], tag[b] = tag[b], tag[a]
    end = sorted((i, a) for a, i in tag.items() if i is not None)
    require([i for i, _ in end] == list(range(10)), "lost original")
    final = [a for _, a in end]
    require(not nx.is_connected(g.subgraph(final[:9])), "no exit")
    return final, delta


def equal_exit(g, edges, sites, q, pinned):
    """All reachable occupations under equal-charge exchanges, up to first split."""
    charges = dict.fromkeys(g, 0)
    charges.update(zip(sites, q))
    queue = deque([(frozenset(sites[:9]), sites[9], [])])
    seen = set()
    legal = [
        (a, b)
        for a, b in edges
        if charges[a] == charges[b] and not (pinned and sites[9] in (a, b))
    ]
    while queue:
        core, probe, path = queue.popleft()
        if (core, probe) in seen:
            continue
        seen.add((core, probe))
        if not nx.is_connected(g.subgraph(core)):
            final, shifts = trace(sites, q, path, g)
            require(
                core == set(final[:9])
                and probe == final[9]
                and not any(shifts.values()),
                "equal price",
            )
            return dict(steps=path, final=final)
        for a, b in legal:
            nxt = core ^ {a, b} if (a in core) != (b in core) else core
            p = b if probe == a else a if probe == b else probe
            if (nxt, p) not in seen:
                queue.append((nxt, p, path + [(a, b)]))
    return dict(connected_occupations=len(seen))


def static(g, meter, s, probe):
    """Seek equality of the disjoint two-star inequality with original probe."""
    require(max(dict(g.degree()).values()) == 3, "valency")
    witnesses = {}
    nodes = set(g)
    full = [v for v in g if len(g[v]) == 3]
    for centers in combinations(full, 2):
        if (probe in centers) != bool(s):
            continue
        tips = sorted(u for v in centers for u in g[v])
        if len(set(tips + list(centers))) < 8 or probe in tips:
            continue
        occupied = (set(centers) | set(tips)) - {probe}
        # A disconnected set of fragments can be joined by the remaining
        # 1+s zero-charge uppers only if its graph distances allow it.
        far = set(occupied)
        for _ in range(1 + s):
            far |= {u for v in far for u in g[v]}
        for upper in combinations(sorted(nodes - occupied - {probe}), 1 + s):
            if "split" in witnesses and not set(upper) <= far:
                continue
            core = occupied | set(upper)
            name = "joined" if nx.is_connected(g.subgraph(core)) else "split"
            if name in witnesses:
                continue
            require(meter.work((tuple(tips), centers)) == F(1, 3), "star work")
            labels = sorted(set(centers) - {probe}) + list(upper)
            groups = [[labels[k], *tips[2 * k : 2 * k + 2]] for k in range(3)]
            witnesses[name] = dict(
                negative=centers,
                positive=tips,
                zero_core=upper,
                groups=groups,
                probe=probe,
                field="1/3",
            )
            if len(witnesses) == 2:
                return witnesses
    return witnesses


def bounds(g, meter, sites, q, r):
    a = dict.fromkeys(g, 0)
    a.update(zip(sites, q))
    potentials = [sum(int(meter.exact[i, j]) * x for i, x in zip(sites, q)) for j in g]
    prices = {}
    for v, w in sorted(g.edges):
        d = a[w] - a[v]
        mean = F(
            d * d * meter.den + 2 * d * (potentials[v] - potentials[w]), 18 * meter.den
        )
        err = abs(d) * r / 9
        prices[v, w] = (mean - err, mean + err)
    return a, prices


def paid_exit(g, m, sites, q, r, pinned):
    """Success requires every prefix, even between two appointments."""
    potentials = [sum(int(m.exact[i, j]) * x for i, x in zip(sites, q)) for j in g]
    edges = [
        (a, b) for a, b in sorted(g.edges) if not pinned or sites[-1] not in (a, b)
    ]
    width = 18 * m.den * r.denominator
    base = [(potentials[a] - potentials[b]) * r.denominator for a, b in edges]
    quadratic = m.den * r.denominator
    error = 2 * m.den * r.numerator
    queue = deque([(sites, {}, [], [])])
    seen = set()
    while queue:
        layout, shifts, path, prices = queue.popleft()
        occupied = dict(zip(layout, q))
        state = (
            tuple(sorted(occupied.items())),
            layout[-1],
            tuple(sorted(shifts.items())),
        )
        if state in seen:
            continue
        seen.add(state)
        if not nx.is_connected(g.subgraph(layout[:9])):
            end, written = trace(sites, q, path, g)
            require(
                end == layout
                and {edges[k]: d for k, d in shifts.items()}
                == {e: d for e, d in written.items() if d},
                "charged route",
            )
            return dict(steps=path, final=layout, upper=prices)
        if len(path) == 6:
            continue
        for j, (a, b) in enumerate(edges):
            if a not in occupied and b not in occupied:
                continue
            delta = occupied.get(b, 0) - occupied.get(a, 0)
            if (
                delta == 0
                and a in occupied
                and b in occupied
                and layout[-1] not in (a, b)
            ):
                continue
            alt = shifts.copy()
            alt[j] = alt.get(j, 0) + delta
            if not alt[j]:
                del alt[j]
            cost = sum(
                d * (quadratic * d + 2 * base[k]) + error * abs(d)
                for k, d in alt.items()
            )
            if cost > 0:
                continue
            new = [b if x == a else a if x == b else x for x in layout]
            queue.append((new, alt, path + [(a, b)], prices + [str(F(cost, width))]))
    return None


def first(g, edges, sites, q, prices, pinned, m, r):
    options = [
        (lo, hi, e)
        for e, (lo, hi) in prices.items()
        if (lo, hi) != (0, 0) and not (pinned and sites[9] in e)
    ]
    price, high, edge = min(options)
    answer = equal_exit(g, edges, sites, q, pinned)
    if "steps" in answer:
        fate = "zero"
    elif price > 0:
        fate = "barrier"
    elif high < 0:
        fate = "cheaper_first"
        route = paid_exit(g, m, sites, q, r, pinned)
        if route:
            fate = "no_overdraft"
            answer.update(route)
    else:
        fate = "unresolved"
    answer.update(fate=fate, first=edge, low=str(price), high=str(high))
    return answer


def histories(g, m, record, known, contrast):
    sites, s = record["layout"], record["charge"]
    edges = sorted(g.edges)
    r = F(record["uniform_residual_upper"])
    require(r < F(7, 4000) and record["native_words_per_collar"] == 81 * 48, "launch")
    require(
        sites == known["sites"] and nx.is_connected(g.subgraph(sites[:9])), "layout"
    )
    require(
        all(nx.is_connected(g.subgraph(sites[k : k + 3])) for k in (0, 3, 6)), "triple"
    )
    words = list(sharp_words(s))
    X = Counter()
    directed = 0
    for q in words:
        for p in words:
            diff = tuple(i for i in range(10) if q[i] != p[i])
            if len(diff) == 2:
                directed += 1
                if 1 in [q[i] for i in diff]:
                    X[diff] += 1
    expect = {pair for k in range(0, 9, 3) for pair in combinations(range(k, k + 3), 2)}
    require(
        len(set(words)) == 81
        and directed == contrast["directed_edges"] == 648
        and set(X) == expect
        and set(X.values()) == {54},
        "group detector",
    )
    require(F(contrast["deficit_upper"]["value"]) < F(1, 10**6), "exchange contrast")
    rows = []
    total = lower = upper = up_first = 0
    for q in words:
        plus = tuple(i for i, v in zip(sites, q) if v == 1)
        minus = tuple(i for i, v in zip(sites, q) if v == -3)
        minimum = m.work((plus, minus))
        total += minimum
        a, prices = bounds(g, m, sites, q, r)
        (action,) = [
            p
            for p in known["adaptive_three"]["decisions"]
            if all(a[i] == x for i, x in p["observed_owner_and_thirds"])
        ]
        path = action["ordered_exchanges"]
        final, shifts = trace(sites, q, path, g)
        require(
            final[-1] == sites[-1]
            and sum(map(len, map(set, path))) == len(set(sum(path, [])))
            and a[path[-1][0]] == 1
            and path[-1][1] not in sites,
            "feedback schedule",
        )

        def price(i):
            return sum(prices[tuple(sorted(edge))][i] for edge in path)

        lower += price(0)
        upper += price(1)
        up_first += sum(prices[tuple(sorted(edge))][1] for edge in path[:-1])
        rows.append(
            dict(
                q=q,
                gradient=str(minimum),
                pinned=first(g, edges, sites, q, prices, True, m, r),
                mobile=first(g, edges, sites, q, prices, False, m, r),
                feedback_upper=str(price(1)),
            )
        )
    require(
        total / 81 == F(record["minimum_gradient"])
        and total / 81 <= F(record["released_work"]) <= total / 81 + r * r / 18,
        "work check",
    )
    require(
        upper / 81 == F(known["adaptive_three"]["mean_total_upper"]["exact"]) < 0,
        "control",
    )
    summary = {}
    for kind in ("pinned", "mobile"):
        count = Counter(row[kind]["fate"] for row in rows)
        locked = [F(row[kind]["low"]) for row in rows if row[kind]["fate"] == "barrier"]
        summary[kind] = dict(
            counts=dict(count), smallest_lock=str(min(locked)) if locked else None
        )
    return dict(
        charge=s,
        sites=sites,
        release=record["released_work"],
        static=static(g, m, s, sites[9]),
        sharp_min=str(min(F(row["gradient"]) for row in rows)),
        feedback_mean_interval=[str(lower / 81), str(upper / 81)],
        feedback_internal_upper=str(up_first / 81),
        summary=summary,
        rows=rows,
    )
