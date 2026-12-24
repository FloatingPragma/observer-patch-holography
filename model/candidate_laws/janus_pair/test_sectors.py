"""Audit the local fresh response both on and off the two measured sectors."""

from itertools import product
import json
from pathlib import Path

import pytest

from ..janus import law as janus, network
from . import sectors
from .exact import add, mul, dot5


def test_all_sector_probabilities():
    # Key by z, the right input sign, the request sign. Both full reports
    # follow from these three numbers and the known question.
    for p, q, z in product(network.ports, network.ports, (-1, 1)):
        rows = {(x, y): (0, 0) for x, y in product((-1, 1), repeat=2)}
        for u in network.ports:
            x, y = janus.reports(p, q, u)
            assert janus.reports(network.pole(p, z), q, u) == (x * z, y)
            rows[x, y] = add(rows[x, y], janus.weight(q, u))
        for (x, y), value in rows.items():
            assert value == add((10, 0), mul((2 * x * y, 0), dot5(p, q)))


def test_opening_rank():
    axes = [p for p in network.ports if p < network.opp[p]]
    assert len(axes) == 6
    # S-I squares to five times the identity, so S is invertible.
    for p, q in product(axes, repeat=2):
        square = sum(
            network.side(p, r) * network.side(r, q) for r in axes if r not in (p, q)
        )
        assert square == 5 * (p == q)
        # Reconstruct the measured parity response for fixed left input
        # and all right inputs, from the six unoriented poles.
        value = (0, 0)
        reduced = (0, 0)
        for u in network.ports:
            s = network.side(0, u) * network.side(p, u)
            value = add(value, mul((s, 0), janus.weight(q, u)))
            if u in axes:
                reduced = add(reduced, mul((2 * s, 0), janus.weight(q, u)))
        assert value == reduced
    assert janus.weight(0, 0) != janus.weight(0, 1)


def test_common_distribution_bound():
    assert max(a * b + a * c - b * c for a, b, c in product((-1, 1), repeat=3)) == 1
    assert add(dot5(0, 1), dot5(0, 10), mul((-1, 0), dot5(1, 10))) == (0, 3)


def test_sectors():
    path = Path(sectors.__file__).with_suffix(".json")
    if json.loads(path.read_text(encoding="utf-8")) != sectors.survey():
        pytest.fail("Janus Pair sectors changed")
