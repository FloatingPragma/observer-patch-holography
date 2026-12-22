"""Audit of the hidden-order archive by coupled counterfactual replay."""

from collections import Counter, defaultdict, deque
import gzip
from hashlib import sha256
import json

import numpy as np

from . import arrival, flight

law = flight.law


def setup():
    load = np.ones(20, int)
    load[[1, 5]] = [2, 0]
    sim = law.ExponentialRepair(load, *flight.apparatus()[0])
    sim.hands[:] = np.eye(5)[4]
    sim.reserve2[:] = 6
    sim.reserve2[:3] = 7
    sim.energy2 = sim.total()
    return sim


def replay(sim, row):
    kind, k, b, mask, outcome = row[:5]
    op = law.Opportunity(flight.KINDS[kind], k, b)
    homes = sim.actors(op)
    labels = ["ready" if (mask >> j) & 1 else "wait" for j in range(len(homes))]
    rec, answers = sim.compare(
        op, recorded_choices=[dict(answer=y) for y in labels + row[5:]]
    )
    assert rec["outcome"] == flight.OUT[outcome]
    assert [a["answer"] for a in answers] == labels + row[5:]
    return rec, answers


def diff(pair, stop=False):
    ((r, p), (s, q)) = pair
    assert r == s
    if stop:
        assert r["outcome"] == "strict" and len(p) == len(q) == 6
        assert p[-1]["home"] == q[-1]["home"] == 5
        assert p[-1]["kind"] == q[-1]["kind"] == "phase"
        p, q = p[:-1], q[:-1]
    pm = [x.pop("probabilities") for x in p]
    qm = [x.pop("probabilities") for x in q]
    assert p == q
    return float(np.max(abs(np.concatenate(pm) - np.concatenate(qm))))


def paired(book):
    coin, prep, rows, audit = book
    queues = defaultdict(list)
    for row in prep:
        assert row[0] == 0
        u, v = arrival.locations()[0][row[1]]
        assert 1 in (u, v) and u + v - 1 in (0, 2)
        queues[u + v - 1].append(row)
    arms = []
    err = 0
    supplied = {}
    for order in flight.WORDS:
        sim = setup()
        Q = {k: deque(v) for k, v in queues.items()}
        for n in order:
            for _ in range(2):
                while True:
                    r = Q[n].popleft()
                    o = replay(sim, r)
                    if id(r) in supplied:
                        err = max(err, diff((supplied[id(r)], o)))
                    else:
                        supplied[id(r)] = o
                    if o[0]["outcome"] != "waiting":
                        assert o[0]["outcome"] == "odd"
                        break
        assert not any(Q.values())
        arms.append(sim)
    assert len(supplied) == len(prep)
    for j, row in enumerate(rows):
        stop = j == len(rows) - 1
        pair = [replay(x, row) for x in arms]
        err = max(err, diff(pair, stop))
        if stop:
            native = np.array([p[-1]["probabilities"][4] for _, p in pair])
            assert abs(audit - native[coin]) < 1e-11
            predicted = arrival.observe(rows)[0]
            gap = float(np.max(abs(predicted - native)))
    return err, gap


def verify():
    raw = gzip.decompress(flight.ARCHIVE.read_bytes())
    assert sha256(raw).hexdigest() == arrival.PIN
    books = json.loads(raw)
    count = Counter()
    worst = np.zeros(2)
    for book in books:
        count.update(books=1, guided=len(book[1]), free=len(book[2]))
        worst = np.maximum(worst, paired(book))
    assert np.max(worst) < 1e-10
    print(
        count,
        "largest discrepancy before the last tag, and in either tag-4 forecast",
        worst,
    )


if __name__ == "__main__":
    verify()
