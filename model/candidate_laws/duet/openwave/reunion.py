"""Time each archived immediate reversal at both ends. Find incompatible local units."""

from fractions import Fraction
import gzip
from hashlib import sha256
from itertools import combinations
import json
from math import sqrt
from pathlib import Path

import numpy as np

from .. import candidate as law
from ..receipts import same
from . import return_time
from .row_04 import mobile

RECEIPT = Path(__file__).with_suffix(".json")


def legs(graph, rows):
    sim = mobile.opening(graph, "D")
    holder = 0
    counts = np.zeros((20, 2), int)
    events = []
    for kind, index, choice, mask, *tags in rows:
        op = law.Opportunity(mobile.KINDS[kind], index, choice)
        actors = sim.actors(op)
        for i, h in enumerate(actors):
            counts[h, 0] += 1
            counts[h, 1] += (mask >> i) & 1
        if mask == (1 << len(actors)) - 1:
            sim.apply(op)
        if sim.load[holder] == 2:
            assert not tags
            continue
        assert kind == 0 and len(tags) == 2
        other = actors[1 - actors.index(holder)]
        assert sim.load[other] == 2
        events.append((holder, other, counts.copy()))
        holder = other
    pairs = []
    for i, ((a, b, start), (c, e, finish)) in enumerate(zip(events, events[1:]), 1):
        assert b == c
        if a != e:
            continue
        interval = (finish - start)[[a, b]]
        pairs.append(
            dict(
                move=i,
                edge=[a, b],
                start=start[[a, b]].tolist(),
                questions=interval[:, 0].tolist(),
                ticks=interval[:, 1].tolist(),
            )
        )
    return len(events), pairs


def incompatible(pairs, key):
    witnesses = []
    for first, second in combinations(pairs, 2):
        if first["edge"] != second["edge"][::-1]:
            continue
        (x, y), (u, v) = first[key], second[key]
        ratio = Fraction(y * v, x * u)
        if ratio > 1:
            witnesses.append((ratio, first["move"], second["move"]))
    return sorted(witnesses, reverse=True)


def reciprocal(first, second):
    assert first["edge"] == second["edge"][::-1]

    def lower(home, away):
        t, q = home["ticks"][0], home["questions"][0]
        a, b = away["ticks"][1], away["questions"][1]
        return min(Fraction(a, t), Fraction(b - a, q - t)) if q > t else Fraction(a, t)

    return lower(first, second) * lower(second, first)


def read(graph, rows):
    count, pairs = legs(graph, rows)
    bad = {}
    for key in ("questions", "ticks"):
        violations = incompatible(pairs, key)
        top, n, m = violations[0]
        bad[key] = dict(pairs=len(violations), worst=str(top), moves=[n, m])
    limits = []
    for first, second in combinations(pairs, 2):
        if first["edge"] != second["edge"][::-1]:
            continue
        value = reciprocal(first, second)
        if value > 1:
            limits.append((value, first["move"], second["move"]))
    if limits:
        ratio, n, m = max(limits)
        bad["both"] = dict(
            pairs=len(limits),
            worst=str(ratio),
            moves=[n, m],
            relative_error_floor=(sqrt(float(ratio)) - 1) / (sqrt(float(ratio)) + 1),
        )
    return dict(
        moves=count, immediate_returns=len(pairs), violations=bad, records=pairs
    )


def difference(rate, stop):
    # A symmetric stopped count. Compare the closed form to a direct probability sum.
    zero = sqrt(stop / (stop + 4 * rate))
    decay = (1 - zero) / (1 + zero)
    assert 2 * rate + stop <= 1
    reach = np.zeros(1201)
    reach[600] = 1.0
    out = np.zeros_like(reach)
    for _ in range(600):
        out += stop * reach
        reach = np.pad(reach, (1, 1))
        reach = (1 - stop - 2 * rate) * reach[1:-1] + rate * (reach[2:] + reach[:-2])
    assert reach.sum() < 1e-12
    for i in range(10):
        assert abs(out[len(out) // 2 + i] - zero * decay**i) < 1e-12
    return dict(
        equal=zero,
        ratio=decay,
        longer_carried=(1 - zero) / 2,
        flat_fail_positive_range=(1 + zero) / 2,
    )


def collect():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    graph = law.graph()
    raw = gzip.decompress(mobile.ARCHIVE.read_bytes())
    digest = sha256(raw).hexdigest()
    assert digest == json.loads(mobile.RECEIPT.read_text())["archive_sha256"]
    rows = json.loads(raw)
    runs = {name: read(graph, rows[name]) for name in ("D", "T")}
    a, b = [r for r in runs["T"]["records"] if r["move"] in (58, 59)]
    assert a["edge"] == [5, 19] and a["edge"] == b["edge"][::-1]
    assert np.array_equal(
        np.array(a["start"]) + np.array([a["questions"], a["ticks"]]).T,
        b["start"][::-1],
    )
    assert reciprocal(a, b) == Fraction(14, 11)
    for h, k in ((a, b), (b, a)):
        assert h["ticks"][0] < k["ticks"][1]
        assert h["questions"][0] - h["ticks"][0] < k["questions"][1] - k["ticks"][1]
    sim = mobile.opening(graph, "D")
    one, both, load = return_time.settings(sim)
    sim.reserve2.fill(6)
    d = float(sim.readiness_amplitudes(sim.store_levels(0))[0][4])
    stop = load * d * d
    return dict(
        archive_sha256=digest,
        runs=runs,
        doublet_low_reserve=dict(
            questions=difference(one, stop),
            ticks=difference(one * d + both * d * (1 - d), stop),
        ),
    )


def verify():
    result = collect()
    if not same(result, json.loads(RECEIPT.read_text())):
        raise ValueError("The two reciprocal clock readings changed")
    return result


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
