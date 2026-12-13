"""Test all four weak origins with one common whole-stock routing."""

from collections import Counter
from fractions import Fraction as F
from itertools import combinations, permutations, product
import json
from pathlib import Path
import sys

import networkx as nx
import numpy as np

from ..mobile_partner import measure as old

HERE = Path(__file__).resolve().parent
source = old.source
src = old.src
WORDS = src.KEYS
ORIGIN = (50, 53, 56, 40)
CARRIED = (34, 53, 56, 40)
C0 = (49, 51, 48, 52, 54, 55)
C1 = (73, 75, 48, 52, 54, 55)
Q = src.prior.Q
UNIT = 10**10


def arms(u):
    return [tuple(sorted((u[i], u[j]))) for i, j in product((0, 1), (2, 3))]


def calibrate(meter, u, tips):
    available = sorted(set(range(80)) - set(tips))
    num = 18 * meter.den
    prices = {p: int(num * meter.work((tips, p))) for p in combinations(available, 2)}
    target = [prices[p] for p in arms(u)]

    def deviations(r):
        return tuple(prices[p] - v for p, v in zip(arms(r), target, strict=True))

    # Generate ALL quadruples admitted within a loose .032 allowance.
    limit = F(4, 125)
    good = [{p for p, v in prices.items() if abs(v - z) <= num * limit} for z in target]
    candidates = []
    for w, x, y in product(available, repeat=3):
        if w == y or x in (w, y):
            continue
        if tuple(sorted((w, y))) not in good[0] or tuple(sorted((x, y))) not in good[2]:
            continue
        for z in available:
            if z in (w, x, y):
                continue
            r = (w, x, y, z)
            if r == u:
                continue
            ds = deviations(r)
            peak = max(map(abs, ds))
            if peak <= limit * num:
                candidates.append((peak, r, ds))
    peak, witness, deltas = min(candidates)
    assert F(peak, num) > F(18, 1000)
    return dict(
        colours=list(tips),
        weak=list(u),
        targets=[str(F(v, num)) for v in target],
        candidates=len(candidates),
        first=list(witness),
        differences=[str(F(v, num)) for v in deltas],
        threshold=str(F(peak, num)),
    )


def pilots():
    # Each old address can reach one of the four destination roles or
    # a private outside address, with no repeats of a destination.
    ideal = arms(range(4))
    score = Counter()
    for d in product(range(5), repeat=4):
        if len(set(d) - {4}) != 4 - d.count(4):
            continue
        wrong = tuple(i for i, (u, v) in enumerate(zip(arms(d), ideal)) if u != v)
        score[wrong] += 1
    assert score[()] == 1 and min(len(w) for w in score if w) == 2
    sufficient = [
        sum(v for bad, v in score.items() if set(bad).isdisjoint(K))
        for k in range(5)
        for K in combinations(range(4), k)
    ]
    assert all(v == 1 for v in sufficient[-5:]) and min(sufficient[:-5]) > 1
    return dict(
        routes=sum(score.values()),
        reject=[sum(v for bad, v in score.items() if len(bad) == k) for k in range(5)],
        subsets=sufficient,
    )


def colour():
    det = src.colours.DET
    scores = Counter()
    for p in permutations(range(6)):
        images = {tuple(k[j] for j in p): v for k, v in det.items()}
        collisions = sum(any(k[j] == k[j + 1] for j in (0, 2, 4)) for k in images)
        overlap = sum(images.get(k, 0) * v for k, v in det.items())
        assert (abs(overlap) == 48) == (collisions == 0)
        scores[(collisions, abs(overlap))] += 1
    assert scores[0, 48] == 48
    assert sum(n for (v, _), n in scores.items() if v == 24) == 672
    return [[a, b, n] for (a, b), n in sorted(scores.items())]


def word(path):
    edges = list(zip(path, path[1:]))
    return edges + edges[-2::-1]


def road(g, i, j):
    d = nx.single_source_shortest_path_length(g, j)
    path = [i]
    while path[-1] != j:
        k = path[-1]
        path.append(min(u for u in g[k] if d[u] < d[k]))
    return path


def replay(t, C, A, D, g, meter, route, expected, target):
    # Every service receives one preceding free field step.
    results = []
    for k, low in enumerate(arms(ORIGIN)):
        stocks = [0] * 80
        for i in C0:
            stocks[i] = 1
        for i in ORIGIN:
            stocks[i] = 6 if i in (50, 56) else 0
        E = D.T @ np.linalg.pinv(D @ D.T) @ np.array([Q[j] for j in stocks])
        flux = np.zeros(len(A))

        def write(i, j, u):
            E[t.seams.index(tuple(sorted((i, j))))] += u if i < j else -u

        for i, j in [(50, 53), (56, 40)]:
            term = next(
                a for a in src.prior.repair_terms(6, 0) if (a.left == 5) == (i in low)
            )
            write(i, j, term.flux)
            stocks[i], stocks[j] = term.left, term.right

        def work():
            return (E @ E + flux @ (flux / A) - E @ C @ (flux / A) / 3) / 18

        w0 = work()
        bills = [0.0]
        events = []
        log = []
        trace = list(range(80))
        for i, j in route:
            assert g.has_edge(i, j)
            flux -= C.T @ E / 3
            E += C @ (flux / A) / 3
            term = src.prior.swap_term(stocks[i], stocks[j])
            assert term.amplitude == 1
            write(i, j, term.flux)
            events.append(int(term.flux))
            stocks[i], stocks[j] = term.left, term.right
            trace[i], trace[j] = trace[j], trace[i]
            assert max(abs(D @ E - [Q[v] for v in stocks])) < 1e-10
            bills.append(work() - w0)
            log.append([stocks[34], stocks[35], stocks[40], stocks[68]])
        assert {i for i, x in enumerate(stocks) if x == 1} == set(expected)
        assert tuple(trace.index(i) for i in C0) == expected
        actual = tuple(i for i, x in enumerate(stocks) if x == 5)
        projected = arms(target)[k]
        cost = meter.work((expected, actual)) - meter.work((expected, projected))
        tested = sum(int(stocks[i] == 5) for i in projected)
        assert (tested == 2) == (cost == 0)

        def rounded(x):
            return round(float(x) * UNIT)

        results.append(
            dict(
                lower=tested,
                word=WORDS[k],
                stationary=str(cost),
                peak=rounded(max(bills)),
                final=rounded(bills[-1]),
                last=rounded(bills[-1] - bills[-2]),
                nonzero=sum(v != 0 for v in events),
                local=log[-1],
            )
        )
    return results


def obstruction(t, D, meter):
    prime = src.search.PRIME
    assert meter.den % prime == 0 and all(
        (3 * f.numerator * f.denominator) % prime for f in t.areas
    )
    flag = t.seams.index((0, 3))

    def gradient(pattern, k):
        colours, minus = old.cfg(pattern, k)
        q = [int(i in colours) - 3 * int(i in minus) for i in range(80)]
        return D.T @ meter.exact @ q

    rows = []
    for k in range(4):
        delta = gradient(old.FINISH, k) - gradient(old.START, k)
        assert int(delta[flag]) % prime
        rows.append(
            [sum(bool(int(x) % prime) for x in delta), str(int(delta[flag]) % prime)]
        )
    # A bridge transposition DOES meet the condition even for arbitrary radiation.
    q = np.zeros(80, int)
    q[0] = -3
    q[[3, 12, 16]] = 1
    j = t.seams.index((0, 16))
    new = q + D[:, j] * src.prior.swap_term(5, 1).flux
    oldE, newE = (D.T @ meter.exact @ v for v in (q, new))
    assert (oldE @ oldE) == (newE @ newE)
    assert np.array_equal(
        newE - oldE, 4 * meter.den * np.eye(len(oldE), dtype=object)[j]
    )
    return dict(
        seam=[0, 3],
        prime=str(prime),
        denominator=str(meter.den),
        charged=rows,
        control=[0, 16, int(oldE[j] // meter.den), int(newE[j] // meter.den)],
    )


def monitor(g, path):
    # Compare preannounced idle and two UL challenges, with equal free waits.
    assert not set(path[1:-1]).intersection((*C1, *CARRIED))
    readings = []
    for operation in [[], [(34, 35)], word(path)]:
        m = [0] * 80
        m[34] = m[40] = 4
        log = []
        for step in range(len(word(path))):
            if step < len(operation):
                i, j = operation[step]
                v = src.prior.swap_term(m[i], m[j])
                assert v.flux == 0 and g.has_edge(i, j)
                m[i], m[j] = v.left, v.right
            log.append([int(m[i] == 4) for i in (34, 35, 68)])
        readings.append(log)
    assert len({tuple(v[0]) for v in readings}) == 3
    assert readings[0][-1] == readings[2][-1]
    return dict(
        sites=[34, 35, 68],
        first=[v[0] for v in readings],
        last=[v[-1] for v in readings],
    )


def run(mounted=False):
    file = old.HERE / "result.json"
    p = json.loads(file.read_bytes())
    t, C, A, D, _, sha = source.chart(1, mounted)
    assert p["archive_sha256"] == sha and p["manifest_sha256"] == source.PINS[0]
    assert all(p["global_test"]["rows"][k]["parts"][1:] == [0, 0] for k in (2, 3, 6, 7))
    g = nx.Graph(t.seams)
    meter = src.prior.Meter(g)
    checks = [calibrate(meter, u, tips) for u, tips in [(ORIGIN, C0), (CARRIED, C1)]]
    moves = [road(g, a, b) for a, b in ((50, 34), (49, 73), (51, 75))]
    # No charged site in the interior or at either end on the UL branch.
    path = road(g.subgraph(set(g) - set((*C1, 53, 56))), 34, 40)
    carry = sum([word(z) for z in moves], [])
    outputs = {}
    for key, extra in [("deliver", []), ("lose", [(34, 35)]), ("replace", word(path))]:
        outputs[key] = replay(
            t, C.toarray(), A, D.toarray(), g, meter, carry + extra, C1, CARRIED
        )
    for k in range(4):
        d, e, f = [outputs[key][k] for key in outputs]
        assert (
            d["lower"] == 2
            and (e["lower"] == 2) == (k >= 2)
            and (f["lower"] == 2) == (k in (1, 2))
        )
        if k >= 2:
            assert d["final"] == e["final"] and e["last"] == 0
        if k == 2:
            assert (
                d["local"] == f["local"]
                and d["final"] == f["final"]
                and d["nonzero"] == f["nonzero"]
            )
    return dict(
        release=p["release"],
        seed=p["seed"],
        manifest_sha256=p["manifest_sha256"],
        archive_sha256=sha,
        prior_sha256=source.digest(file),
        unit=UNIT,
        pilots=pilots(),
        colour=colour(),
        checks=checks,
        carriage=moves,
        bookings=len(carry),
        swap=path,
        routes=outputs,
        monitor=monitor(g, path),
        obstruction=obstruction(t, D.toarray().astype(int), meter),
    )


if __name__ == "__main__":
    data = run("--mounted" in sys.argv)
    path = HERE / "result.json"
    if "--write" in sys.argv:
        path.write_text(json.dumps(data, indent=2) + "\n")
    assert data == json.loads(path.read_bytes())
    print("Weak pilots, blind paths, colour test and denominator obstruction verified.")
