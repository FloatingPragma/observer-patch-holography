"""Audit the retained direction independently of the twelve-port fit."""
from collections import Counter
from itertools import product
from math import cos, pi, sin, sqrt
from multiprocessing import Pool
import os

import numpy as np
import pytest

from . import retain
from .. import law, return_net
from ...janus import network
from ...janus.law import Page


def rotate(u, r):
    c = cos(pi/5)
    return c*r+sin(pi/5)*np.cross(r, u)+(1-c)*(r@u)*u


def test_response_and_memory():
    v = law.V
    for axis, u in enumerate(v):
        prior = (1+v@u)/12
        after = np.array([rotate(u, r) for r in v])
        assert np.max(abs(prior@after-u/3)) < 1e-12
        for middle, r in enumerate(v):
            # Weight the two probe orbits independently of the histogram reader.
            table = np.array(retain.service.odd(axis, middle))
            means = np.array([(3-sqrt(5))*(np.array(law.SIGN[q])[a]@table[a])/10
                              + (sqrt(5)-1)*(np.array(law.SIGN[q])[b]@table[b])/10
                              for q, (a, b) in enumerate(zip(law.SMALL, law.LARGE, strict=True))])
            assert np.max(abs(means-v@after[middle])) < 1e-11
    for r in v:
        answers = [v@rotate(u, r) for u in v if u@r > -.99]
        assert len(answers) == 11
        assert min(np.max(abs(a-b)) for k, a in enumerate(answers)
                   for b in answers[:k]) > .01


def test_scheduler_and_discrimination():
    for level in (0, 1):
        for seed in range(3):
            sig, book = retain.settle(level, seed, False)
            for order in range(3):
                pages, books, _ = return_net.settle(
                    level, seed, 1, order,
                    service=lambda *args: retain.answer(*args, control=False))
                assert all(stack[-1] == book for stack in books)
                assert network.digest(pages, books) == sig
    # Change just the saved local first page in the response table.
    # An incoming reply fixes the axis regardless of this label.
    middle = Page(1, 1, 1, 1)
    incoming = Page(1, 0, 1, 1)
    changes = 0
    for q, bits in product(law.PORTS, range(4)):
        for probe in law.SMALL[q]+law.LARGE[q]:
            pole = probe, bits
            old = retain.answer([incoming, middle], incoming, None, q, pole, 1, control=False)
            new = retain.answer([middle, middle], incoming, None, q, pole, 1, control=False)
            alt = retain.answer([middle, middle], incoming, None, q, pole, 1, control=True)
            assert old == new
            changes += new != alt
    assert changes > 0


def test_held_out():
    rows = retain.records()
    assert len(rows) == 2
    for level, record in enumerate(rows):
        assert record["first"] == 53200000+level*100000
        assert record["count"] == (4096, 8192)[level]
        assert all(len(bytes.fromhex(record[k])) == 32 for k in ("digest", "control", "training"))
        sources = record["sources"]
        assert len(sources) == len(record["homes"]) == 20*4**level
        assert sum(i != j for j, i in enumerate(sources)) == (11, 60)[level]
        assert sources[0] == (2, 8)[level]
        if level:
            assert sources[12] == 4
        expected = 1/3, (1+sqrt(5))/18, cos(pi/5), sin(pi/5)
        for j, home in enumerate(retain.individual(record)):
            for (_, lo, hi), target in zip(home, expected, strict=True):
                assert lo < target < hi
            assert home[-1][1] > 0
            assert bool(record["homes"][j][-1]) == (sources[j] != j)
        raw, control, target = retain.comparison(record)
        assert raw[1] < 0 < raw[2] < control[1] < target < control[2]
        assert sum(r[-1] for r in record["raw"]) == (11, 60)[level]*record["count"]


@pytest.mark.skipif(not os.environ.get("OPH_REPLAY_KERNEL"), reason="Pinned Collider required")
def test_full_contacts():
    # Include the 256 training openings separately in the full replay.
    root = os.environ["OPH_REPLAY_KERNEL"]
    with Pool(2) as pool:
        for record in retain.records():
            level = record["level"]
            first = record["first"]+256
            streams = [retain.verified(root, pool, level, first, 6, c) for c in (False, True)]
            n = len(record["sources"])
            raw = Counter()
            for (_, book), (_, twin) in zip(*streams, strict=True):
                retain.read(book, twin, record["sources"], [[0]*8 for _ in range(n)], raw)
            assert sum(raw.values()) == 6*(11, 60)[level]
