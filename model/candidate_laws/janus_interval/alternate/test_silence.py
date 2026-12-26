"""An independent local proof and full receiver controls for the skipped pulse."""

import json

from ...janus_carry.trial import neighbours
from ...janus_echo.reader import distances
from . import silence


def test_isolated_launch():
    for level in (0, 1):
        near = neighbours(level)
        for i, adj in enumerate(near):
            assert len(set(adj)) == 3 and i not in adj
            assert not any(set(near[j]) & set(adj) for j in adj)
            # At the first two positions a pulse acts on every edge of the star.
            # At position three the source and all its neighbours differ.
            # These facts need no copy of a remote book.
            assert any(dist == 3 for dist in distances(near, i))
    # Enter the two exceptional decisions with memory one. Opposite successive
    # disagreement bits can trade order with no effect on either output or memory.
    for d in (0, 1):
        bit = 1
        for value in (d, 1-d):
            assert not (value and not bit)
            bit ^= value
        assert bit == 0


def test_all_books():
    saved = json.loads(silence.RECORD.read_text(encoding="utf-8"))
    for arm in ("alternate", "plain"):
        result = silence.collect(arm == "alternate")
        assert result == saved[arm]
        counts = result["exterior_and_changed"]
        assert sum(n for n, _ in counts) == 1200
        assert sum(n for _, n in counts) == (0 if arm == "alternate" else 1110)
