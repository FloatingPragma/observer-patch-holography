from itertools import product
from math import cos, isclose, pi, sin, sqrt
from pathlib import Path
import json
import os
from subprocess import check_output

import numpy as np
import pytest

from . import measure, search, service
from .. import law, return_net


def test_exact_classification_and_alignment():
    assert search.verify() == 120
    with pytest.raises(ValueError):
        search.exact(search.projections(), None, 1, 1)
    for p in law.PORTS:
        for v in (p, law.network.opp[p]):
            assert service.ends(p, service.odd(p, v)) == (v, v)


def test_unit_response_full_menu_and_composition():
    # Independently integrate the sign tables on the original real atlas.
    for i, j in product(law.PORTS, repeat=2):
        p, v = law.V[i], law.V[j]
        axial = p*(p@v)
        rest = v-axial
        transverse = np.cross(v, p)
        reply = service.odd(i, j)
        first, second = service.ends(i, reply)
        assert first == j
        if abs(p@v) < .9:
            assert all(reply)
            back = tuple(search.sign(i, second, k, -1) for k in range(15))
            # The reverse traversal is a different private sign table with
            # exactly the same public probabilities for every fresh request.
            assert sum(x != y for x, y in zip(reply, back, strict=True)) == 3
            assert not (search.projections() @ (np.array(reply)-back)).any()
            assert service.ends(i, back) == (first, second)
        for n, signs in enumerate((law.SIGN[j], reply, law.SIGN[second])):
            target = axial + cos(n*pi/5)*rest + sin(n*pi/5)*transverse
            means = (law.V @ law.U.T) @ signs / abs(law.V @ law.U.T).sum(axis=1)
            assert np.max(abs(means-law.V@target)) < 1e-13
            if n == 1 and abs(p@v) < .9:
                assert set(np.flatnonzero(means > .84)) == {first, second}


def test_pentagon_and_ten_distinct_responses():
    for p in law.PORTS:
        for v in law.PORTS:
            if v in (p, law.network.opp[p]):
                continue
            current = v
            seen = set()
            for _ in range(5):
                seen.add(tuple(law.SIGN[current]))
                response = service.odd(p, current)
                seen.add(response)
                current = service.ends(p, response)[1]
            assert current == v and len(seen) == 10


@pytest.mark.parametrize("level", [0, 1])
def test_three_schedules_and_panels(level):
    seed = 123456
    runs = [return_net.settle(level, seed, 1, i, service=service.service) for i in range(3)]
    assert len({law.network.digest(pages, logs) for pages, logs, _ in runs}) == 1
    assert len({tuple(trace) for _, _, trace in runs}) == 3
    contacts = [pair for group in measure.panels(level).values() for pair in group]
    assert len(contacts) == (7, 24)[level]
    assert len({h for pair in contacts for h in pair}) == 2*len(contacts)


def test_collider_smoke_if_configured():
    root = os.environ.get("OPH_REPLAY_KERNEL")
    if not root or not Path(root, "janus.js").is_file():
        return
    with service.install(root) as script:
        for level in range(2):
            lines = check_output(["node", str(script), str(level), "123456", "3"]).splitlines()
            for seed, line in zip(range(123456, 123459), lines, strict=True):
                assert json.loads(line) == measure.independent((level, seed))


def test_score_from_direct_coordinates():
    for p, v, t in product(law.PORTS, repeat=3):
        a, b, r = law.V[[p, v, t]]
        if abs(a@b) > .9:
            continue
        row = measure.classify([(q, 1, 1, 1) for q in (p, v, t)])
        e = (b-a*(a@b))/law.S
        f = np.cross(b, a)/law.S
        next_axis = law.V[service.ends(p, service.odd(p, v))[1]]
        for mode, target in [("reverse", b), ("forward", next_axis)]:
            _, _, scores, ok, bad = measure.estimate(mode, 1, [[*row, 1]])
            assert np.allclose(scores, (e@r, f@r, np.sign(a@b)*(a@r)), rtol=0, atol=1e-13)
            assert (ok, bad) == (r@target > .99, r@target < -.99)


def test_responses_on_reserved_releases():
    found = {}
    for level, record in enumerate(measure.records()):
        assert (record["first"], record["count"]) == measure.RELEASES[level]
        assert record["level"] == level
        assert record["panels"] == {k: len(v) for k, v in measure.panels(level).items()}
        assert len(bytes.fromhex(record["digest"])) == 32
        totals = {name: [0, 0] for name in record["panels"]}
        for name, mode, slot, rows in record["rows"]:
            totals[name][slot] += sum(row[-1] for row in rows)
            n, d, values, ok, bad = measure.estimate(mode, slot, rows)
            assert n > 0 and isclose(d, sqrt(2*np.log(3840)/n))
            assert max(abs(a-b) for a, b in zip(values, measure.target(mode, slot), strict=True)) <= d
            assert not bad
            if slot and mode in ("reverse", "forward"):
                assert ok > 0
            key = name, mode, slot
            assert key not in found
            found[key] = n, d, values
        for name, batches in totals.items():
            assert batches == [record["count"] * record["panels"][name]]*2
    assert len(found) == 32
    for name in ("small", *measure.NAMED, "others"):
        for mode in measure.SWITCH.values():
            assert found[name, mode, 0][0] == found[name, mode, 1][0]
    for source, target in (measure.NAMED, reversed(measure.NAMED)):
        _, w, z = found[source, "once", 1]
        _, d, observed = found[target, "forward", 1]
        for (lo, hi), value in zip(measure.square(z, w), observed[:2], strict=True):
            assert lo-d <= value <= hi+d
