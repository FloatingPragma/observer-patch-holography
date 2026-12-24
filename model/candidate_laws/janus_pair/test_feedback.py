"""An invariant reader cannot measure a source from the relative sign."""

from itertools import product
from pathlib import Path
import json

import pytest

from ..janus import law as janus, network
from . import feedback, law


def test_right_input_autonomous():
    for x, y, z, t, u, v in product((-1, 1), repeat=6):

        def pair(j, q, a, b, c):
            return law.Report(j, janus.Page(a, q, c, a * c), janus.Page(b, q, c, b * c))

        first = pair(1, 0, x, y, z)
        for peer in (0, 2):
            other = pair(peer, 1, t, u, v)
            _, p = law.retain(0, first, other, True)
            assert p == network.pole(0, y * z)


def test_comparison_residual():
    assert feedback.affine((1, 5), (2, 8), (12, 38))
    assert not feedback.affine((1, 5), (2, 8), (12, 39))
    assert feedback.affine((1, 1), (4, 4), (144, 144))


def test_feedback():
    path = Path(feedback.__file__).with_suffix(".json")
    if json.loads(path.read_text(encoding="utf-8")) != feedback.survey():
        pytest.fail("Janus Pair contact readings changed")
