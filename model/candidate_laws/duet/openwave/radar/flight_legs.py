"""Test positive directed travel times from identified consecutive payments."""

from fractions import Fraction
import gzip
from hashlib import sha256
import json
from itertools import pairwise
from math import exp, log10

from ... import candidate as law
from ...quantum.instrument import Branch, event
from ..calorimeter import flight
from . import order_clock


def chains(rows, sim):
    """Extend only through a lone half with no intervening deposit."""
    start = next(i for i, r in enumerate(rows) if flight.OUT[r[4]] == "strict")
    ticks = [0] * 20
    questions = [0] * 20
    changes = [0] * 20
    spare = [int(i in (3, 4)) for i in range(20)]
    traces = [[] for _ in spare]
    for index, (k, i, bit, mask, status) in enumerate(rows[start + 1 :], start + 1):
        op = law.Opportunity(flight.KINDS[k], i, bit)
        homes = sim.actors(op)
        for j, h in enumerate(homes):
            ticks[h] += (mask >> j) & 1
            questions[h] += 1
        action = flight.OUT[status]
        if action == "released":
            assert op.kind == "face" and i == 0 and sum(spare) == 2
            h = homes[bit]
            spare[h] += 2
            changes[h] += 1
            traces[h] = []
        if action != "transferred":
            continue
        assert op.kind == "reserve" and mask == 3
        a, b = homes[bit], homes[1 - bit]
        assert spare[a] > 0
        marks = {h: (ticks[h], questions[h], changes[h], spare[h]) for h in (a, b)}
        entry = (a, b, index, marks)
        path = traces[a] + [entry]
        traces[a] = []
        traces[b] = path if spare[b] == 0 else []
        spare[a] -= 1
        spare[b] += 1
        changes[a] += 1
        changes[b] += 1
        yield path


def ceiling(times, error=0):
    a, b, c, d = times
    return Fraction((a + error) * (c + error), (b - error) * (d - error))


def example(run, path):
    first, middle, last = path[-3:]
    a, b = first[:2]
    if middle[:2] != (b, a) or last[:2] != (a, b):
        return None
    # Before each transfer the payer has one spare half and the other
    # none. Each pair of marks is consecutive on both price-change lists.
    for i, (h, j, _, obs) in enumerate((first, middle, last)):
        if obs[h][3] != 1 or obs[j][3] != 0:
            return None
        if any(obs[x][2] != first[3][x][2] + i for x in (a, b)):
            return None

    def elapsed(k):
        def delta(h, x, y):
            return y[3][h][k] - x[3][h][k]

        return [
            delta(a, first, middle),
            delta(b, first, middle),
            delta(b, middle, last),
            delta(a, middle, last),
        ]

    return dict(
        run=run,
        homes=[a, b],
        rows=[e[2] for e in path[-3:]],
        ready=elapsed(0),
        questions=elapsed(1),
    )


def distant(path, contacts):
    """Extend a round trip through more than one identified transfer per leg."""
    b = path[-1][1]

    def gap(h, left, right):
        return path[right][3][h][0] - path[left][3][h][0]

    for i, (a, _, _, _) in enumerate(path[:-2]):
        if a == b or tuple(sorted((a, b))) in contacts:
            continue
        for j in range(i, len(path) - 2):
            if path[j][1] != b:
                continue
            for k in range(j + 1, len(path) - 1):
                if path[k][1] == a:
                    yield ceiling(
                        [
                            gap(a, i, k),
                            gap(b, j, j + 1),
                            gap(b, j + 1, -1),
                            gap(a, k, k + 1),
                        ]
                    )


def fit(times, ratio):
    """Equal positive flight times, with both empty clock periods free."""
    a, b, c, d = times
    scale = Fraction(a + d * ratio, c + b * ratio)
    leg = (a - b * ratio * scale) / 2
    assert leg == (c * scale - d * ratio) / 2 and leg > 0
    return [str(scale), str(leg)]


def far_wait(rows, n, paid=False):
    """Replay one prefix through settlement, then check a possible continuation."""
    sim = order_clock.setup.opening(1, 4)
    for i, (k, index, choice, mask, status, *extras) in enumerate(rows):
        op = law.Opportunity(flight.KINDS[k], index, choice)
        answers = [
            "ready" if mask >> j & 1 else "wait" for j in range(len(sim.actors(op)))
        ]
        observed = [dict(answer=x) for x in answers + extras]
        result, _ = sim.compare(op, recorded_choices=observed)
        assert result["outcome"] == flight.OUT[status]
        if result["outcome"] == "released":
            break
    assert i == 102 and max(abs(sim.cycles.T @ sim.electric)) <= 2
    assert (sim.load == 1).all() and sim.reserve2.sum() == 124
    assert law.OFFER_WEIGHTS == (0.65, 0.25, 0.10) and law.BETA == 1 / 16
    assert law.MINIMUM2 == 6 and len(sim.mesh.pair) == 30
    # A shortest path to 1 drains one unit of weighted distance at each step.
    links = [[] for _ in range(20)]
    for a, b in sim.mesh.pair.tolist():
        links[a].append(b)
        links[b].append(a)

    def distances(source):
        queue = [source]
        d = {source: 0}
        for a in queue:
            for b in links[a]:
                if b not in d:
                    d[b] = d[a] + 1
                    queue.append(b)
        assert len(d) == 20
        return d

    d = distances(1)
    assert max(d.values()) == distances(2)[11] == 5
    probability = 1.0

    def approved(a, b, idle=False):
        nonlocal probability
        kind = "load" if idle else "reserve"
        op = event(sim, tuple(sorted((a, b))), int(a > b), kind)
        record, bits = sim.compare(op, Branch((0, 0)))
        assert record["outcome"] == ("quiet" if idle else "transferred")
        assert len(bits) == 2
        probability *= (13 if idle else 2) / 1200
        for r in bits:
            assert r["probabilities"][0] >= exp(-5 / 16) - 1e-12
            probability *= r["probabilities"][0]
        sim.check()

    routed = sum(d[h] * (int(sim.reserve2[h]) - 6) for h in d)
    assert routed <= 20
    for _ in range(routed):
        a = next(h for h in d if h != 1 and sim.reserve2[h] > 6)
        approved(a, next(b for b in links[a] if d[b] == d[a] - 1))
    assert sim.reserve2[1] == 10
    approved(1, 2)
    path = [2, 3, 4, 7, 16, 11]
    clocks = [0] * 20
    assert n % 2 == 0
    visits = [10, 11] * (n // 2) if paid else [11] * n
    for a, b in pairwise(path + visits + path[-2::-1]):
        assert sim.reserve2[1] == 9 and sim.reserve2[a] == 7
        if a == b:
            assert a == 11
            b = 10
            approved(a, b, idle=True)
        else:
            assert sim.reserve2[b] == 6
            approved(a, b)
            assert sim.reserve2[b] == 7 and sim.reserve2[a] == 6
        clocks[a] += 1
        clocks[b] += 1
    assert clocks[2] - 1 == 1 and clocks[11] - 1 == n + 1
    lower = (exp(-10 / 16) / 600) ** (31 + n)
    assert probability >= lower
    return dict(
        park=routed,
        path=path,
        extra=n,
        sender=clocks[2] - 1,
        remote=clocks[11] - 1,
        block=31 + n,
        log10_floor=log10(lower),
        log10_example=log10(probability),
    )


def verify():
    data = gzip.decompress(order_clock.ARCHIVE.read_bytes())
    assert sha256(data).hexdigest() == order_clock.DIGEST
    trials = json.loads(data)
    assert len(trials) == 26
    sim = order_clock.setup.opening(1, 4)
    transfers = returns = 0
    triples = []
    farther = []
    contacts = {tuple(pair) for pair in sim.mesh.pair.tolist()}
    for run, rows in enumerate(trials):
        for path in chains(rows, sim):
            transfers += 1
            if len(path) >= 2 and path[-2][0] == path[-1][1]:
                returns += 1
            if len(path) < 3:
                continue
            case = example(run, path)
            if case is not None:
                triples.append(case)
            farther.extend(distant(path, contacts))

    def order(e):
        return ceiling(e["ready"])

    best = min(triples, key=order)
    excluded = sum(order(e) <= 1 for e in triples)
    outer = next(e for e in triples if e["run"] == 0 and e["homes"] == [8, 18])
    control = next(e for e in triples if e["run"] == 16 and e["homes"] == [3, 2])
    assert (transfers, returns, len(triples), excluded) == (475, 103, 16, 6)
    assert len(farther) == 2 and min(farther) == Fraction(201, 8)
    assert best["run"] == 12 and best["ready"] == [58, 73, 23, 26]
    for clock in ("ready", "questions"):
        times = best[clock]
        assert best == min(triples, key=lambda e: ceiling(e[clock]))
        assert ceiling(times, 3) < 1 < ceiling(times, 4)
        assert ceiling(times, 2) < Fraction(15, 16)  # e^(-1/16) > 1-1/16
        assert ceiling(outer[clock]) < 1
        assert [ceiling(e[clock]) < 1 for e in triples] == [
            order(e) < 1 for e in triples
        ]
    same = fit(control["ready"], Fraction(1))
    variable = fit(best["ready"], Fraction(3, 4))
    return dict(
        extension=far_wait(trials[12], 16),
        paid=far_wait(trials[12], 16, paid=True),
        same=same,
        variable=variable,
        transfers=transfers,
        returns=returns,
        triples=len(triples),
        excluded=excluded,
        farther=len(farther),
        best=best,
        outer=outer,
        control=control,
    )


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
