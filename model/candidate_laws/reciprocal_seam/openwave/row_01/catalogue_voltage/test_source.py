"""Cross-check all legal openings against a filter on actual neighbour contacts."""

from fractions import Fraction as Q
from itertools import combinations
import json
from pathlib import Path

from model.candidate_laws.reciprocal_seam.openwave.row_01.catalogue_voltage import (
    check as src,
)


def test_candidates():
    _, g, z = src.chart(False)
    raw = src.run()
    assert (
        json.dumps(raw, indent=2) + "\n"
        == (Path(__file__).parent / "readings.json").read_text()
    )
    for other in (None, 1240, 1592):
        d = {1572} if other is None else {1572, other}
        legal = {}
        for trip in combinations(sorted(set(g) - d - {1575}), 3 * len(d)):
            busy = d | set(trip)
            enabled = {(a, b) for a in d for b in g[a] if b not in busy}
            if enabled != {(1572, 1575)}:
                continue
            assert not any(g[k] - (busy | {1575}) for k in d - {1572})
            legal[trip] = sum(
                (Q(z[i], 204) * (-3 if i in d else 1) for i in busy), Q(0)
            )
        assert legal == dict(src.candidates(g, z, d))
        assert raw["layouts"][str(other or "none")]["eligible"] == len(legal)
        # Any allowed exterior colour has the same offset as these seats.
        removable = [
            i
            for i in g
            if i not in d | {1575} and z[i] == -29 and not any(i in g[j] for j in d)
        ]
        assert len(removable) >= 3 * len(d) - len(
            set.union(*(g[i] for i in d)) - d - {1575}
        )


def test_signal():
    x = Q(-3, 2)
    for j in range(-9, 15):
        t = Q(j, 12)
        p, y, s = src.signal(x, t)
        assert y == -Q(1, 6)
        assert p == Q(9, 4) * (s - Q(1, 18))
        assert (p == 0) == (t in (0, 1))
        # With a different voltage, even a fraction can have zero mean cost.
        assert src.signal(x + 3 * t * (1 - t), t)[0] == 0
