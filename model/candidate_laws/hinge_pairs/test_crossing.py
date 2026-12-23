"""Crossing controls and the independent shortest path prediction."""

from fractions import Fraction as Q
import json
from pathlib import Path
import numpy as np
import pytest
from . import crossing


@pytest.mark.parametrize(
    "seed,control", [(14130260, False), (14130261, False), (14130260, True)]
)
def test_crossing(seed, control):
    root = Path(__file__).parent
    if control:
        root = root.parent / "hinge_corners"
    got = crossing.run(seed, control)
    assert got == json.loads((root / f"crossing_{seed}.json").read_text())
    assert got["triples"] == 19 * 14 and got["interference"] == 55
    d = 5 if control else 7
    sign = 1 if seed == 14130260 else -1
    assert Q(got["centre"]) == sign * 2 * Q(128, d**4) ** 2
    c, y = got["panels"]
    assert c["counts"] == [8] * 4 + [6] * 2
    assert y["counts"] == [8] * 6
    for report, t, values in (
        (c, 4, (-2 * sign, -3 * sign, -3 * sign)),
        (y, 6, (3, 2, 3)),
    ):
        assert report["time"] == t
        assert list(map(Q, report["pulse"])) == [v * Q(2, d) ** t for v in values]
        assert Q(report["ratio"]) == Q(d, 5)


def test_routes_on_every_disk():
    s = crossing.Screen(5)
    for h, turn in zip(crossing.CENTRES, crossing.TURNS, strict=True):
        chart = crossing.unfold(s, h, 6, origin=(0, 0, 0, turn))
        loc = {v[:3]: k for k, v in chart.items()}
        start = loc[-2, 0, 0]
        dest = loc[1, 0, 0]
        off = s.across[h, (2 - turn) % 3]
        # Count walks with and without the centre and the other edited home.
        for remove, in_four, in_six in ((None, 1, 1), (h, 0, 0), (off, 1, 1)):
            v = np.zeros(s.n_homes, dtype=int)
            v[start] = 1
            for t in range(1, 7):
                v = v[s.across].sum(axis=1)
                if remove is not None:
                    v[remove] = 0
                if t <= 4:
                    assert v[h] == (in_four if t == 4 else 0)
                assert v[dest] == (in_six if t == 6 else 0)
