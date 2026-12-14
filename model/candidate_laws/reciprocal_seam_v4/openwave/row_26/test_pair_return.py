"""Independent counting, calibration reversal and detector control."""

import json
from math import pi, sqrt, sin

from ...runner import check
from . import pair_return as p


def test_coverage():
    out = p.run()
    check(out, json.loads(p.OUT.read_bytes()))
    rows = out["projection"]
    assert len(set(tuple(x) for x, _, _ in rows)) == 56
    assert sum(sum(counts) for _, counts, _ in rows) == 1220408
    assert sum(counts[2] for _, counts, _ in rows) == 409913
    assert sum(counts[1] + counts[3] for _, counts, _ in rows) == 307890
    for different, expected in [(False, 456107), (True, 456411)]:
        assert (
            sum(
                n + k
                for pattern, (n, _, k, _), _ in rows
                if (pattern[2] != pattern[3]) == different
            )
            == expected
        )


def test_orientation_and_control():
    for pattern, _, outer in json.loads(p.OUT.read_bytes())["projection"]:
        dl, dr, a, c, lft, rgt = pattern
        for f in [0, -1]:
            s = p.setting(pattern, f)
            # Inferred initial D locations from the settled reading and write.
            for i, step, q in [(1, dl, a), (2, dr, c)]:
                double_here = (q == -1) != bool(step)
                j = 0 if i == 1 else 3
                edge = (min(i, j), max(i, j))
                sign = 1 if (i == edge[0]) == double_here else -1
                assert sign * s.fluxes[0][s.edges.index(edge)] == f + 3 * bool(step)
            hit, outside, _ = p.read(s)
            w = sqrt((pi / 4) ** 2 + 1 / (24 if f == 0 else 72) ** 2)
            r = 1 - ((pi / 4) * sin(w) / w) ** 2
            correction = r ** (lft + rgt) * (1 - r) if a != c else 0
            assert abs(outside - hit - correction) < 1e-13
            if not f:
                # Reconstruct the outer match rate independently from weak.json.
                left, right, joint = outer
                match = (
                    (joint if c == 0 else left - joint)
                    if a == 0
                    else (right - joint if c == 0 else 1 - left - right + joint)
                )
                assert abs(match - outside) < 2e-12
