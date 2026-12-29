from itertools import product
from math import sqrt
import os
from pathlib import Path
from subprocess import check_output
import json

import numpy as np
import pytest

from . import changing, extension, measure, order, search
from .. import law

PORTS = law.PORTS
PHI = (1+sqrt(5))/2


def test_changing_axes_certificate():
    assert extension.verify() == 12**3
    # Compare against an independent real-coordinate composition at every question.
    for p, b, v in product(PORTS, repeat=3):
        a, c = extension.target(p, b, v)
        vector = order.turn(law.V[b], order.turn(law.V[p], law.V[v]))
        assert np.max(abs(law.V@vector-(a+c*PHI)/(25*PHI**2))) < 1e-13
    # The lower bound is not a failure of a particular optimizer.
    d = search.projections()
    small = extension.small(d)
    bound = sum(int(abs(a+2*b)) for x in (small, d-small) for a, b in x[:, 8].T)
    assert bound == 15
    a, b = extension.target(0, 1, 9)[:, 8]
    assert a+2*b == 77 > 5*bound


def test_all_implemented_thresholds():
    for blocks in extension.programs().values():
        for row in range(3):
            width = 10 if row == 1 else 5
            for j in range(15):
                for sign in (-1, 1):
                    for orientation in (0, 1):
                        total = sum(changing.verdict(sign*blocks, (j, orientation, row, idx, bits))
                                    for idx in range(5) for bits in range(4))
                        assert total*width == 20*(2*orientation-1)*sign*blocks[row, j]


def test_numerators_and_order_scores_survive_alignment():
    for p, b, v in product(PORTS, repeat=3):
        raw, target = order.forecast(p, b, v)
        for t in PORTS:
            j, k, q = order.compact(p, b, v, t)
            folded, other = order.forecast(0, j, k)
            assert max(abs(x-y) for x, y in zip(target, other, strict=True)) < 1e-12
            assert np.max(abs(raw@law.V[t]-folded@law.V[q])) < 1e-12


def test_program_tampering_is_detected():
    code = extension.program(0, 1, 9).copy()
    code[0, 0] += 1
    assert (extension.columns()@code.flatten() != extension.target(0, 1, 9).flatten()).any()


@pytest.mark.parametrize("level", [0, 1])
def test_three_schedules_full_prefix(level):
    seed = 123456
    runs = [changing.return_net.settle(level, seed, 1, i, service=changing.reply,
                                       prepare=changing.preparation) for i in range(3)]
    digest = order.independent((level, seed))[1]
    assert all(law.network.digest(pages, logs) == digest for pages, logs, _ in runs)
    root = os.environ.get("OPH_REPLAY_KERNEL")
    if root and Path(root, "janus.js").is_file():
        with changing.install(root) as script:
            rows = check_output(["node", str(script), str(level), str(seed), "3"]).splitlines()
            for i, row in enumerate(rows):
                if json.loads(row) != order.independent((level, seed+i)):
                    raise ValueError(f"Divergent replay {level} {i}")


def test_planned_comparisons():
    records = order.records()
    assert len(records) == 2
    for level, record in enumerate(records):
        assert record["level"] == level
        assert (record["first"], record["count"]) == order.RELEASES[level]
        assert len(bytes.fromhex(record["digest"])) == 32
        groups = measure.panels(level)
        assert set(groups) == set(record["rows"])
        for name, contacts in groups.items():
            n, d, scores = order.score(record["rows"][name])
            assert n == len(contacts)*record["count"]
            assert all(abs(value-expected) <= d for value, expected in scores)
            assert scores[0][0]-d > 1/9
            assert all(value-d > -expected for value, expected in scores[1:])
