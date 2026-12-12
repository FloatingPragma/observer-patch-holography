"""Independent check of six-colour cuts, mobile routes and held outside stock."""

import argparse
import json
from collections import Counter, deque
from fractions import Fraction
from hashlib import sha256
from itertools import combinations, product
from pathlib import Path

import networkx as nx
import numpy as np
import sympy as sp

HERE = Path(__file__).resolve().parent
# Empty, tracked colour, tracked upper/lower, partner upper/lower, guard,
# fixed background colour and fixed lower. The labels are local to this check.
Q = (0, 1, 0, -3, 0, -3, 0, 1, -3)
CORE = {1, 2, 3}


def witness():
    # Rebuild signed words by completing ordered pairs with the missing colour.
    def eps(a, b, c):
        return 0 if len({a, b, c}) != 3 else (1 if (b - a) % 3 == 1 else -1)

    table = {}
    for word in product(range(3), repeat=6):
        pairs = [word[i : i + 2] for i in (0, 2, 4)]
        if any(a == b for a, b in pairs):
            continue
        missing = [3 - a - b for a, b in pairs]
        value = eps(*missing)
        for c, (a, b) in zip(missing, pairs, strict=True):
            value *= eps(c, a, b)
        if value:
            table[word] = value
    assert len(table) == 48
    cuts, projections = {}, {}
    for size in (1, 2, 3):
        for left in combinations(range(6), size):
            if size == 3 and 0 not in left:
                continue
            right = [i for i in range(6) if i not in left]
            entries = sp.zeros(3**size, 3 ** (6 - size))
            overlap = 0
            for w, v in table.items():
                a, b = ([w[i] for i in part] for part in (left, right))
                entries[int("".join(map(str, a)), 3), int("".join(map(str, b)), 3)] = v
                if size == 3:
                    overlap += v * eps(*a) * eps(*b)
            if size == 3:
                projections[str(left)] = str(Fraction(overlap**2, 48 * 36))
            eig = (entries * entries.T).eigenvals()
            cuts[str(left)] = {str(v / 48): n for v, n in eig.items()}
    certified = json.loads((HERE / "readings.json").read_bytes())["witness"]
    assert cuts == certified["squared_schmidt_coefficients_by_multiplicity"]
    assert projections == certified["independent_three_colour_singlets"]
    return projections


def wiring(archive, d):
    sphere = archive / "level1/level1-seed2026120113.npz"
    assert (
        sha256(sphere.read_bytes()).hexdigest()
        == "7d8e08e1537ba838aebe0c90dc107acd0b1048e784758bcff4c1a42f4b3c0a1e"
    )
    with np.load(sphere) as data:
        neighbours, rows = data["neighbors"], data["primary_rows"]
        accepts = [
            {int(v) for i, v in enumerate(w) if rows[u, 7] & (1 << i)}
            for u, w in enumerate(neighbours)
        ]
    g = nx.Graph()
    g.add_nodes_from(range(80))
    g.add_edges_from((u, v) for u in g for v in accepts[u] if u in accepts[v])
    assert g.number_of_edges() == 105
    H = sp.Matrix(nx.laplacian_matrix(g, nodelist=list(range(80))).toarray())[:-1, :-1]
    K = d * H.inv(method="DM")
    assert H * K == d * sp.eye(79) and all(x.is_integer for x in K)
    return g, np.array(K.tolist(), dtype=object)


def build(g, K, d, homes, centres, missing, exterior, arm):
    labels = [0] * 80
    for c in homes:
        labels[c] = 8
        for u in g[c]:
            labels[u] = 7
    for u in exterior:
        assert labels[u] == 0
        labels[u] = 7
    for t in missing:
        for u in g[t]:
            if labels[u] == 0:
                labels[u] = 6
    for c, t in zip(centres, missing, strict=True):
        labels[c] = 0
        labels[t] = 8
    charges = [Q[i] for i in labels]
    p = [int(v) for v in K @ charges[:-1]] + [0]
    assert sum(charges) == 0
    field = {(u, v): p[u] - p[v] for u, v in g.edges}
    tips = []
    for c, t, s in zip(centres, missing, arm, strict=True):
        labels[c], labels[t] = (2, 5) if s == "U" else (3, 4)
        field[min(c, t), max(c, t)] += Q[labels[c]] * d * (1 if c < t else -1)
        for u in sorted(set(g[c]) - {t}):
            labels[u] = 1
            tips.append(u)
    assert all(
        sum(field[min(u, v), max(u, v)] * (1 if u < v else -1) for v in g[u])
        == Q[labels[u]] * d
        for u in g
    )
    return bytes(labels), field, tips


def group_labels(g, x, included):
    groups = nx.connected_components(
        g.subgraph([i for i, v in enumerate(x) if v in included])
    )
    return [part for part in groups if any(x[i] == 1 for i in part)]


def direct(g, d, x, field, path, mobile, budget=0):
    # Full post-strict field on all seams, including the held partners.
    current = field.copy()
    norm0 = sum(v * v for v in current.values())
    trace = []
    labels = list(range(80))
    y = bytearray(x)
    for a, b in path:
        assert a < b and y[a] in mobile | {0} and y[b] in mobile | {0}
        current[a, b] += d * (Q[y[b]] - Q[y[a]])
        y[a], y[b] = y[b], y[a]
        labels[a], labels[b] = labels[b], labels[a]
        delta = sum(v * v for v in current.values()) - norm0
        assert delta <= budget * d and delta % d == 0
        trace.append(str(delta // d))
    return y, trace, labels


def explore(g, d, x, field, mobile, all_support, limit=4):
    allowed = [e for e in field if all(x[u] in mobile | {0} for u in e)]
    nw = {i: set(g[i]) for i in g}

    def separated(z):
        sites = {i for i, v in enumerate(z) if v in (mobile if all_support else CORE)}
        reached = set()
        fringe = {z.index(1)}
        while fringe:
            i = fringe.pop()
            reached.add(i)
            fringe |= (nw[i] & sites) - reached
        return any(z[i] == 1 for i in sites - reached)

    start = tuple(field[e] for e in allowed)
    seen = {(x, start)}
    q = deque([(x, start, (), 0)])
    capped = False
    while q:
        z, links, word, cost = q.popleft()
        for k, (a, b) in enumerate(allowed):
            if z[a] == z[b]:
                continue
            shift = d * (Q[z[b]] - Q[z[a]])
            flux = links[k] + shift
            new = cost + flux * flux - links[k] ** 2
            if new > 0:
                continue
            w = bytearray(z)
            w[a], w[b] = w[b], w[a]
            item = bytes(w), links[:k] + (flux,) + links[k + 1 :]
            if item in seen:
                continue
            if len(word) >= limit:
                capped = True
                continue
            seen.add(item)
            path = word + ((a, b),)
            if separated(w):
                final, trace, _ = direct(g, d, x, field, path, mobile)
                assert len(group_labels(g, final, mobile if all_support else CORE)) >= 2
                return {"path": path, "change": trace}
            q.append((*item, path, new))
    return {"capped" if capped else "closed": len(seen)}


def chart(archive, g):
    # Each directed gateway carries a corner. A connected component merges
    # the native dart orbit and the regions straddling missing seams.
    with np.load(archive / "level1/level1-seed2026120113.npz") as data:
        nb = data["neighbors"].tolist()
    corners = nx.Graph()
    for u, row in enumerate(nb):
        for v in row:
            corners.add_edge((u, v), (v, nb[v][(nb[v].index(u) + 1) % 3]))
            if v not in g[u]:
                corners.add_edge((u, v), (v, u))
    faces = list(nx.connected_components(corners))
    assert len(faces) == 27 and sum(map(len, faces)) == 240
    f = {dart: i for i, face in enumerate(faces) for dart in face}
    return {e: (f[e], f[e[::-1]]) for e in g.edges}, list(map(len, faces))


def release(trial, faces, d, x, field, g):
    import math

    sides, size = faces
    mult = math.lcm(*size)

    def fixed(E, B):
        # Six times the conserved form on integer-scaled readings.
        return sum(
            6 * E[e] ** 2 - 2 * E[e] * (B[i] - B[j]) for e, (i, j) in sides.items()
        ) + sum(n * b * b for n, b in zip(size, B, strict=True))

    mobile = CORE | {4, 5, 6}
    support = nx.node_connected_component(
        g.subgraph([i for i, v in enumerate(x) if v <= 6]), x.index(1)
    )
    contacts = sorted((u, v) for u in support if x[u] == 1 for v in g[u] if x[v] == 7)
    swaps = []
    for u, v in contacts:
        y = bytearray(x)
        y[u], y[v] = y[v], y[u]
        assert Q[x[u]] == Q[x[v]]
        if len(group_labels(g, y, CORE)) > 1:
            swaps.append([u, v])
    trial["available_sites"] = sorted(support)
    trial["vacancies"] = sum(x[u] == 0 for u in support)
    trial["extra_colour_disconnections"] = swaps
    B = [0] * len(size)
    E = field.copy()
    unit = d
    initial = fixed(E, B)
    missing = {
        "full": (mobile, True),
        "tagged": (mobile, False),
        "original": (CORE, False),
    }
    delayed = {}
    for step in range(1, 257):
        curl = [0] * len(size)
        for e, (a, b) in sides.items():
            curl[a] += E[e]
            curl[b] -= E[e]
        B = [
            3 * (v * mult - 2 * c * (mult // n))
            for v, c, n in zip(B, curl, size, strict=True)
        ]
        E = {e: 3 * mult * E[e] + (B[a] - B[b]) // 3 for e, (a, b) in sides.items()}
        unit *= 3 * mult
        assert fixed(E, B) * d * d == initial * unit * unit
        assert all(
            sum(E[min(u, v), max(u, v)] * (1 if u < v else -1) for v in g[u])
            == Q[x[u]] * unit
            for u in g
        )
        # During one terminal booking B stays fixed. Completing the square
        # leaves the effective seam F = E - C B/6 for every increment.
        effective = {e: 6 * E[e] - (B[a] - B[b]) for e, (a, b) in sides.items()}
        for name, (allowed, expanded) in list(missing.items()):
            record = explore(g, 6 * unit, x, effective, allowed, expanded, limit=4)
            if "capped" in record:
                record = explore(
                    g, 6 * unit, x, effective, allowed, expanded, limit=1000
                )
                assert "capped" not in record
            if "path" not in record:
                continue
            after = E.copy()
            y = bytearray(x)
            for i, (a, b) in enumerate(record["path"]):
                after[a, b] += unit * (Q[y[b]] - Q[y[a]])
                y[a], y[b] = y[b], y[a]
                change = fixed(after, B) - fixed(E, B)
                assert change == int(record["change"][i]) * unit and change <= 0
            delayed[name] = {"wait": step, "denominator": 108 * unit, **record}
            del missing[name]
        if not missing:
            break
    trial["wait_tests"] = delayed
    trial["no_route_through_256"] = sorted(missing)


def scheduled(x, field, d, faces, g, bookings):
    """Certify selected appointments in integers, rounding only the output."""
    from math import lcm

    sides, size = faces
    multi = lcm(*size)
    edges = list(sides)
    dual = list(sides.values())

    def form(E, B):
        return sum(
            6 * v * v - 2 * v * (B[i] - B[j]) for v, (i, j) in zip(E, dual, strict=True)
        ) + sum(n * z * z for n, z in zip(size, B, strict=True))

    E = [field[e] for e in edges]
    B = [0] * len(size)
    y = bytearray(x)
    owner_scale = d
    initial = form(E, B)
    # Exact common denominator increase. The step preserves the form, so
    # this scalar also traces the excess during an idle interval.
    previous = initial
    report = []
    for wait, a, b in bookings:
        for _ in range(wait):
            curl = [0] * len(size)
            for v, (i, j) in zip(E, dual, strict=True):
                curl[i] += v
                curl[j] -= v
            interim = [
                multi * v - 2 * (multi // n) * c
                for v, c, n in zip(B, curl, size, strict=True)
            ]
            E = [
                (3 * multi) * v + interim[i] - interim[j]
                for v, (i, j) in zip(E, dual, strict=True)
            ]
            B = [3 * v for v in interim]
        factor = (3 * multi) ** wait
        owner_scale *= factor
        initial *= factor * factor
        assert form(E, B) == previous * factor * factor
        assert y[a] in CORE | {0} and y[b] in CORE | {0}
        E[edges.index((a, b))] += owner_scale * (Q[y[b]] - Q[y[a]])
        y[a], y[b] = y[b], y[a]
        recorded = Counter()
        for (u, v), value in zip(edges, E, strict=True):
            recorded[u] += value
            recorded[v] -= value
        assert all(recorded[u] == owner_scale * Q[y[u]] for u in g)
        previous = form(E, B)
        assert previous <= initial
        ticks = (previous - initial) * 10**12 // (108 * owner_scale * owner_scale)
        report.append(
            {"wait": wait, "edge": [a, b], "change_in_trillionths": [ticks, ticks + 1]}
        )
    groups = group_labels(g, y, CORE)
    assert len(groups) >= 2
    return {"steps": report, "colour_components": [sorted(group) for group in groups]}


def run(archive):
    primary = json.loads((HERE / "connected.json").read_bytes())
    results = json.loads((HERE / "routes.json").read_bytes())
    sha = sha256((archive / "level1/manifest.json").read_bytes()).hexdigest()
    assert sha == primary["level1_manifest_sha256"] == results["level1_manifest_sha256"]
    packs = json.loads(
        (HERE.parent / "recovered_constituents/readings.json").read_bytes()
    )["packings"]
    projections = witness()
    d = int(results["work_change_denominator"]) // 18
    g, K = wiring(archive, d)
    K = np.vectorize(int, otypes=[object])(K)
    faces = chart(archive, g)
    barrier = json.loads((HERE / "barriers.json").read_bytes())
    appointments = json.loads((HERE / "appointments.json").read_bytes())
    counts = Counter()
    checks = Counter()
    tests = []
    for order, part in primary["orders"].items():
        homes = packs[order]["centres"]
        for index, (row, reported) in enumerate(
            zip(part["rows"], results["orders"][order]["rows"], strict=True)
        ):
            for s, r in zip(results["arms"], reported, strict=True):
                counts["tested"] += 1
                x, field, tips = build(g, K, d, homes, *row[:3], s)
                for name in ("disconnect", "two_triplets"):
                    if name not in r:
                        continue
                    route, expected, labels, *joint = r[name]
                    y, trace, numbers = direct(g, d, x, field, route, CORE)
                    assert trace == expected
                    groups = group_labels(g, y, CORE)
                    assert len(groups) >= 2
                    assert sorted(
                        sorted(tips.index(numbers[i]) for i in group if y[i] == 1)
                        for group in groups
                    ) == [v for v in labels if v]
                    if name == "two_triplets":
                        assert len(groups) == 2 and sum(map(len, groups)) == 9
                        assert all(
                            sum(y[i] == 1 for i in group) == 3
                            and sum(y[i] == 3 for i in group) <= 1
                            for group in groups
                        )
                        assert projections[str(tuple(labels[0]))] == joint[0] == "1/3"
                    counts[name] += 1
                extra = barrier["orders"][order]["rows"][index][
                    results["arms"].index(s)
                ]
                for name in ("disconnect", "two_triplets"):
                    if name not in extra:
                        continue
                    path, expected, labels, *joint = extra[name]
                    peak = max(map(int, expected))
                    assert peak > 0
                    y, trace, numbers = direct(g, d, x, field, path, CORE, peak)
                    assert trace == expected
                    groups = group_labels(g, y, CORE)
                    assert len(groups) >= 2 and sorted(
                        sorted(tips.index(numbers[i]) for i in group if y[i] == 1)
                        for group in groups
                    ) == [v for v in labels if v]
                    if name == "two_triplets":
                        assert len(groups) == 2 and sum(map(len, groups)) == 9
                        assert all(
                            sum(y[i] == 1 for i in group) == 3
                            and sum(y[i] == 3 for i in group) <= 1
                            for group in groups
                        )
                        assert projections[str(tuple(labels[0]))] == joint[0] == "1/3"
                    counts["positive_" + name] += 1
                if "disconnect" in r:
                    continue
                result = explore(g, d, x, field, CORE, False, limit=1000)
                assert result == {"closed": r["closed_sublevel_classes"]}
                trial = {"order": order, "index": index, "arm": s, "fixed": result}
                for boundary_kind, mask in [
                    ("guard", {6}),
                    ("partner", {4, 5}),
                    ("both", {4, 5, 6}),
                ]:
                    for complete in (False, True):
                        key = boundary_kind + ("_expanded" if complete else "_tagged")
                        record = explore(
                            g, d, x, field, CORE | mask, complete, limit=1000
                        )
                        trial[key] = record
                        checks[key + "_" + next(iter(record))] += 1
                if "path" not in trial["both_tagged"]:
                    release(trial, faces, d, x, field, g)
                    for k in trial["wait_tests"]:
                        checks["delayed_" + k] += 1
                    if trial["extra_colour_disconnections"]:
                        checks["equal_colour"] += 1
                if "disconnect" in extra:
                    key = f"{order}/{index}/{s}"
                    sequence = appointments.pop(key)
                    previous = 0
                    bookings = []
                    for t, u, v in sequence:
                        assert t > previous
                        bookings.append((t - previous, u, v))
                        previous = t
                    trial["separate_bookings"] = scheduled(
                        x, field, d, faces, g, bookings
                    )
                    checks["separate_bookings"] += 1
                else:
                    available = nx.node_connected_component(
                        g.subgraph([i for i, v in enumerate(x) if v in CORE | {0}]),
                        tips[0],
                    )
                    assert len(available) == extra["available"]
                    assert all(
                        nx.is_connected(g.subgraph(y))
                        for y in combinations(available, 9)
                    )
                    trial["no_geometry"] = sorted(available)
                    checks["geometric_exclusions"] += 1
                tests.append(trial)
    assert not appointments
    return {
        "level1_manifest_sha256": sha,
        "protocol_sha256": sha256((HERE / "AUDIT_TEST.md").read_bytes()).hexdigest(),
        "denominator": 18 * d,
        "reviewed": counts,
        "controls": checks,
        "trials": tests,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path, required=True)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    report = run(args.archive)
    print(report["reviewed"], report["controls"])
    text = json.dumps(report, separators=(",", ":")) + "\n"
    receipt = HERE / "audit-controls.json"
    if args.write:
        receipt.write_text(text)
    else:
        assert text == receipt.read_text()
