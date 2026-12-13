"""Work of moving all nine identified holders, resolved by a return clock."""

from fractions import Fraction as F
from hashlib import sha256
from itertools import permutations, product
import json
from pathlib import Path
import sys

import networkx as nx
import numpy as np

from ...check_readings import check
from ...row_13.protected_route import measure as prev
from ..bare_reference import study as old
from ..independent_offset.study import chart, rnd
from ..partner_reference.study import cost

HERE = Path(__file__).resolve().parent
START = (32, 33, 35, 17, 14, 15, 70, 29, 31)
LOCAL = (*START[:3], 14, 15, 13, *START[6:])
SLOTS = [
    0,
    38,
    40,
    101,
    143,
    190,
    211,
    237,
    268,
    285,
    310,
    334,
    350,
    380,
    412,
    428,
    438,
    452,
    517,
    534,
    576,
    588,
    625,
    637,
    643,
    731,
    747,
]
HOLD = 1020
TOL = 3e-8


def routes(g):
    out = []
    for u in product(*(sorted(set(g[i]) - {19}) for i in START)):
        if len(set(u)) < 9:
            continue
        if any(not nx.is_connected(g.subgraph(u[b : b + 3])) for b in (0, 3, 6)):
            continue
        if nx.is_connected(g.subgraph(u)):
            out.append(u)
    return out


def plan(u):
    # Reverse each path so that every recipient has just become vacant.
    route = nx.DiGraph((i, j) for i, j in zip(START, u, strict=True) if i != j)
    assert nx.is_directed_acyclic_graph(route)
    seq = []
    for j in reversed(list(nx.topological_sort(route))):
        for i in route.predecessors(j):
            seq.append((i, j))
    return seq


def check_tags(g, u, traded, companion=19):
    order = list(u)
    if traded:
        order[6], order[7] = order[7], order[6]
    weak = order[::3]
    pairs = [order[i + 1 : i + 3] for i in (0, 3, 6)]
    tips = sum(pairs, [])
    hits = []
    for v in permutations([*weak, companion], 3):
        if all(
            nx.is_connected(g.subgraph([a, *p])) for a, p in zip(v, pairs, strict=True)
        ) and nx.is_connected(g.subgraph([*v, *tips])):
            hits.append(v)
    assert hits == [tuple(weak)]
    return weak


def book(t, x, seq):
    changes = np.zeros(len(t.seams), int)
    x = list(x)
    for u, v in seq:
        step = prev.src.swap_term(x[u], x[v])
        assert step.amplitude == 1
        x[u], x[v] = step.left, step.right
        changes[t.seams.index(tuple(sorted((u, v))))] += step.flux * (
            1 if u < v else -1
        )
    return x, changes


def verify_moves(t, u, traded, seq, companion=19):
    colours = prev.src.colour_arms()[0]
    signals = []
    for stock in prev.audit.source(nx.Graph(t.seams)):
        tag = "".join("L" if stock[i] == 5 else "U" for i in [32, 17])
        example = None
        for word in colours:
            staged = list(stock)
            for i, c in zip(prev.src.TIPS, word, strict=True):
                staged[i] = c
            if traded:
                staged, _ = book(t, staged, [prev.ACTIVE])
            after, J = book(t, staged, seq)
            assert all(staged[i] == after[j] for i, j in zip(START, u, strict=True))
            assert after[companion] == staged[19]
            before, L = book(t, after, seq[::-1])
            assert before == staged and np.array_equal(L, -J)
            if example is None:
                example = J
            assert np.array_equal(J, example)
        signals.append((tag, example))
    assert len(signals) == 4
    return dict(signals)


def instruments(f):
    angles = np.angle(f.phase)

    def row(n):
        return np.r_[1, np.cos((n + 0.5) * angles)]

    inverse = np.linalg.inv(np.stack([row(n) for n in SLOTS]))
    return inverse, row(HOLD) @ inverse


def listen(f, instr, W, c, J):
    # Common incoming pulse c, additional write J. All writes occur at one appointment.
    a = f.write @ J
    overlap = a * c.conj()
    assert abs(overlap.imag).max() < 1e-12
    h = abs(a) ** 2 + 2 * overlap.real
    visibility = np.exp(-2 * np.sum(abs(a) ** 2))
    bound = abs(float(W)) + np.sum(abs(h) * 2 * f.nu / np.cos(np.angle(f.phase) / 2))
    assert bound < 6 * np.pi

    def contrast(n):
        w = f.phase**n
        return np.exp(
            -1j * n * float(W) / 6
            + np.dot(abs(a) ** 2, w - 1)
            + 2j * (overlap.real @ w.imag)
        )

    def read(n):
        return -6 * np.angle(contrast(n + 1) * contrast(n).conjugate())

    trace = np.array([read(n) for n in SLOTS])
    inverse, predict = instr
    measured = inverse[0] @ trace
    held = predict @ trace
    assert abs(measured - float(W)) < 1e-9 and abs(held - read(HOLD)) < 1e-9
    return trace, held, visibility, bound


def row(t, m, D, f, instr, record, u, traded, tag, J, example):
    q, E = record
    q = np.array(q, dtype=object)
    if traded:
        d = q[70] - q[29]
        q[29], q[70] = q[70], q[29]
        E = E.copy()
        E[t.seams.index(prev.ACTIVE)] += m.den * d
    q1 = q + D @ J
    assert list(q[list(START)]) == list(q1[list(u)])
    assert q1[13] == (1 if u[5] == 13 else q[17])
    W = cost(m, q1) - cost(m, q)
    K = F(int(J @ (2 * E + m.den * J.astype(object))), 18 * m.den)
    c = f.write @ np.asarray(E / m.den, float)
    trace, held, visibility, cap = listen(f, instr, W, c, J)
    assert abs(trace[0] - float(K)) < 1e-10
    out = dict(
        word=tag, work=rnd(K), stationary=rnd(W), radiation=rnd(K - W), held=rnd(held)
    )
    if example:
        out["trace"] = list(map(rnd, trace))
    return out, K, W, visibility, cap


def shell(lo, hi):
    # Whole work for U-first on the two held routes. Interval extrema are monotone.
    out = []
    eps = F(1, 1000)
    for (n, p), sign in [(lo, -1), (hi, 1)]:
        delta = n - p + sign * 2 * eps
        P = p - sign * eps
        assert delta > 0 and P > 0
        out.append([rnd(delta + delta * delta / (2 * P)), rnd(delta / P)])
    assert all(a > b for a, b in zip(*out, strict=True))
    return dict(error=float(eps), low=out[0], high=out[1])


def rigid(g, dist, D, m):
    # Assign the best-connected labels first, intersecting exact distance shells.
    order = sorted(START, key=lambda i: -len(set(g[i]) & set(START)))

    def visit(path):
        if len(path) == 9:
            yield tuple(path[order.index(i)] for i in START)
            return
        k = order[len(path)]
        possible = set(range(80)) - {19}
        for i, j in zip(order, path):
            possible.intersection_update(np.flatnonzero(dist[j] == dist[i, k]))
        for j in sorted(possible):
            yield from visit(path + [int(j)])

    images = list(visit([]))
    all_moved = sorted(
        (max(int(dist[i, j]) for i, j in zip(START, u)), u)
        for u in images
        if all(i != j for i, j in zip(START, u))
    )
    assert len(all_moved) == 20 and all_moved[0][0] < all_moved[1][0]
    cuts = []
    kept = []
    shifted = []
    examples = []
    for _, v in all_moved:
        partners = [
            j
            for j in range(80)
            if all(dist[i, 19] == dist[u, j] for i, u in zip(START, v))
        ]
        assert len(partners) <= 1
        examples.append([list(v), partners])
        for traded in (False, True):
            u = list(v)
            if traded:
                u[6], u[7] = u[7], u[6]
            for a in (0, 1):
                p = np.zeros(80, object)
                p[u] = [0 if a else -3, 1, 1, 0, 1, 1, -3 if a else 0, 1, 1]
                n = p.copy()
                n[u[3]] = -3
                diff = old.prev.region(D, m, u, n)[1] - old.prev.region(D, m, u, p)[1]
                cuts.append(diff)
                for j in [19, *partners]:
                    q = p.copy()
                    q[j] = -3
                    x = cost(m, n) - cost(m, q) + F(1, 2)
                    (kept if j == 19 else shifted).append(x)
    assert min(cuts) > 0 and min(shifted) > 0 and sum(a < 0 for a in kept) == 79
    return dict(
        embeddings=len(images),
        moved=len(all_moved),
        near=all_moved[0][0],
        choices=examples,
        fixed_negative=sum(a < 0 for a in kept),
        following_positive=len(shifted),
        following_min=rnd(min(shifted)),
        cut_min=rnd(min(cuts)),
        cut_max=rnd(max(cuts)),
    )


def transfers(g, u, companion):
    seq = []
    for i, j in plan(u):
        path = min(nx.all_shortest_paths(g, i, j))
        out = list(zip(path, path[1:]))
        seq += out + out[:-1][::-1]
    if companion == 15:
        seq.extend([(19, 17), (17, 14), (14, 15)])
    return seq


def run(mounted=False):
    raw = (old.HERE / "result.json").read_bytes()
    head = json.loads(raw)
    t, m, D, f, digest = chart(mounted)
    assert (
        digest == head["archive_sha256"]
        and head["manifest_sha256"] == prev.old.source.PINS[0]
    )
    q = np.zeros(80, object)
    q[[32, 17]] = -3
    q[list(prev.src.TIPS)] = 1
    initial = D.T @ (m.exact @ q)
    reports, _, _ = prev.src.services(t, D, initial, m)
    all_routes = routes(m.graph)
    assert len(all_routes) == 3
    instr = instruments(f)
    shortest = nx.floyd_warshall_numpy(m.graph, nodelist=range(80))

    def shape(v):
        return shortest[np.ix_(v, v)]

    cases = []
    Kdiff = set()
    lines = []
    controls = []
    min_visibility = 1
    cap = 0
    sphere = rigid(m.graph, shortest, D, m)
    target = tuple(sphere["choices"][0][0])
    assert sphere["choices"][0][1] == [15]
    for i, u in enumerate([*all_routes, LOCAL, target, target]):
        companion = 15 if i == 5 else 19
        if i < 4:
            assert u[3:6] == (14, 15, 13)
        seq = plan(u) if i < 4 else transfers(m.graph, u, companion)
        blocks = []
        for traded in (False, True):
            weak = check_tags(m.graph, u, traded, companion)
            impulses = verify_moves(t, u, traded, seq, companion)
            tests = {}
            data = []
            for tag in ["LL", "LU", "UL", "UU"]:
                out, k, w, v, c = row(
                    t,
                    m,
                    D,
                    f,
                    instr,
                    reports[tag],
                    u,
                    traded,
                    tag,
                    impulses[tag],
                    not traded and tag.startswith("U") and i < 2,
                )
                data.append(out)
                tests[tag] = (k, w)
                min_visibility = min(min_visibility, v)
                cap = max(cap, c)
            for key in "LU":
                (n, a), (p, b) = tests[key + "L"], tests[key + "U"]
                if i < 4:
                    Kdiff.add(n - p)
                elif i == 4:
                    assert n < p and a < b
                else:
                    assert n > p and a > b
                if i < 3:
                    lines.append(a - b)
                if key == "U" and not traded:
                    controls.append((n, p))
            blocks.append(dict(traded=traded, weak=weak, rows=data))
        cases.append(
            dict(
                to=list(u),
                companion=companion,
                moves=[list(e) for e in seq],
                changed=int(np.count_nonzero(shape(START) != shape(u)) // 2),
                blocks=blocks,
            )
        )
    assert len(Kdiff) == 1 and max(lines) < 0
    diff = Kdiff.pop()
    assert diff == F(1, 2) - F(int(initial[t.seams.index((14, 17))]), 3 * m.den)
    return dict(
        release=head["release"],
        manifest_sha256=head["manifest_sha256"],
        archive_sha256=digest,
        seed=head["seed"],
        prior_sha256=sha256(raw).hexdigest(),
        start=list(START),
        slots=SLOTS,
        hold=HOLD,
        gain=rnd(sum(abs(instr[0][0]))),
        held_gain=rnd(sum(abs(instr[1]))),
        visibility=rnd(min_visibility),
        phase_cap=rnd(cap / 6),
        gap=str(diff),
        least_line=rnd(-max(lines)),
        shell=shell(*controls[:2]),
        cases=cases,
        rigid=sphere,
    )


if __name__ == "__main__":
    result = run("--mounted" in sys.argv)
    path = HERE / "result.json"
    if "--write" in sys.argv:
        path.write_text(json.dumps(result, indent=2) + "\n")
    check(result, json.loads(path.read_text()), {}, floats=TOL)
    print({k: v for k, v in result.items() if k not in ("cases", "slots", "rigid")})
