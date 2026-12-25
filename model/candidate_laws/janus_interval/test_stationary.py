"""Count every fixed profile. Compare both readings to the same empty launch."""

import json
from math import isclose, log, sqrt

from ..janus_carry.trial import neighbours
from ..janus_echo.reader import distances
from . import search
from . import stationary as experiment
from .test_patches import null_space


def test_profiles():
    for level, dimension, reach in ((0, 6, 1), (1, 12, 3)):
        near = neighbours(level)
        n = len(near)
        full = (1 << n) - 1
        rows = search.responses(near, 1)[0]
        assert rows == [(1 << i) | sum(1 << j for j in adj) for i, adj in enumerate(near)]
        kernel = null_space(rows, n)
        assert len(kernel) == 1 << dimension
        # Testing the basis suffices for self-orthogonality of the whole kernel.
        basis = {}
        for v in kernel:
            while v:
                lead = v.bit_length()
                if lead not in basis:
                    basis[lead] = v
                    break
                v ^= basis[lead]
        assert len(basis) == dimension
        assert all((u & v).bit_count() % 2 == 0 for u in basis.values() for v in basis.values())

        balls = []
        for i in range(n):
            dist = distances(near, i)
            balls.append([sum(1 << j for j, d in enumerate(dist) if d <= r)
                          for r in range(reach + 2)])

        def both(mask, radius):
            return (any(not (row[radius] & mask) for row in balls)
                    and any(not (row[radius] & (mask ^ full)) for row in balls))

        assert any(both(mask, reach) for mask in kernel)
        assert not any(both(mask, reach + 1) for mask in kernel)
        if level:
            x, k = experiment.MARKS, experiment.SHORT
            assert k in kernel and k.bit_count() == 30
            assert all((r & x).bit_count() % 2 == k >> i & 1 for i, r in enumerate(rows))
            assert x.bit_count() == min((x ^ a).bit_count() for a in kernel) == 15
            assert not (balls[16][3] & (full ^ k))
            assert all(d > 5 or not ((k >> j) & 1) for j, d in enumerate(distances(near, 78)))


def probabilities(x):
    y = x ** 1.5
    return {name: (1-y)/12 + (x-y)*cos/4 + (y if name == "same" else 0)
            for name, cos in zip(("same", "opposite", "acute", "obtuse"),
                                 (1, -1, 1/sqrt(5), -1/sqrt(5)), strict=True)}


def test_readers():
    result = experiment.collect()
    assert result == json.loads(experiment.RECORD.read_text(encoding="utf-8"))
    a = (1+1/sqrt(5))/2
    h = -a*log(a)-(1-a)*log(1-a)
    f, short = probabilities(1/16), probabilities(1/4)
    multiplicity = {"same": 1, "opposite": 1, "acute": 5, "obtuse": 5}
    path = dict(same=1/16, acute=15*a/80, obtuse=15*(1-a)/80)
    for name, quiet in (("path", path), ("end", f)):
        steps = 2 if name == "path" else 1
        reference = -steps * sum(multiplicity[k]*p*log(p) for k, p in quiet.items())
        if steps == 2:
            change = 25/48*(log(3)-h)
            assert isclose(change, 0.265155106, abs_tol=1e-9)
        else:
            change = -sum(multiplicity[k]*(short[k]-p)*log(p) for k, p in f.items())
            assert isclose(change, -0.044652050, abs_tol=1e-9)
        width = steps * log(max(quiet.values()) / min(quiet.values()))
        for group, size in (("inside", 30), ("outside", 50)):
            n = result["count"] * 11 * size
            error = width * sqrt(log(16/0.05)/(2*n))
            scores = []
            for arm in ("empty", "marked"):
                counts = result["groups"][arm][group][name]
                assert sum(counts.values()) == steps*n
                score = -sum(count*log(quiet[k]) for k, count in counts.items())/n
                target = reference + (change if group == "inside" and arm == "marked" else 0)
                assert abs(score-target) <= error
                scores.append(score)
            if group == "inside":
                assert (scores[1]-scores[0]) * (1 if steps == 2 else -1) > 2*error
            else:
                assert scores[0] == scores[1]
