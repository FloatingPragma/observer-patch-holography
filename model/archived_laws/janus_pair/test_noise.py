"""Audit the delivered correction without using the held-out input."""

from itertools import product
from pathlib import Path
import json

import pytest

from ..janus import law as janus, network
from . import law, noise, reader


def test_exhaust_exchange_and_split():
    def report(j, a, b, c, d):
        return law.Report(j, janus.Page(a, 0, c, a * c), janus.Page(b, 0, d, b * d))

    for signs in product((-1, 1), repeat=8):
        old = report(1, *signs[:4])
        for peer in (0, 2):
            other = report(peer, *signs[4:])
            p, q = law.retain(0, old, other, True)
            i = reader.predecessor([(1, old.right.x), (peer, other.right.x)], 0)
            raw = reader.sign((old, other)[i])
            assert noise.forecast(raw, old, other, 0) == network.side(p, q)


def test_same_books_and_corrected_prediction():
    base = Path(__file__).parent
    original = json.loads((base / "split.json").read_text(encoding="utf-8"))["runs"][1]
    measured = noise.survey()
    first = measured["runs"][0]
    assert first["sha256"] == original["sha256"]
    assert first["raw"] == original["errors"]
    if json.loads((base / "noise.json").read_text(encoding="utf-8")) != measured:
        pytest.fail("Janus Pair error decomposition changed")
