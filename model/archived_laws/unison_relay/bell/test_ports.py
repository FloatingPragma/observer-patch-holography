"""Check local strategies, conditional singlet targets and a real Relay encounter."""

from itertools import product
from math import sqrt
import numpy as np
from ...chime import ports
from ..latency.phase import runs
from . import certificate as c


def test_sharp_thresholds():
    r = c.report()
    v, e = r["visibility"], r["uniform_error"]
    assert v < 0.8 < r["port_chsh_visibility"]
    for sign, frame in [(1, ports.N), (-1, ports.M)]:
        g = frame @ frame.T
        # Independent port CHSH check across all 12^4 settings.
        vals = np.array(
            [
                abs(g[a, b] + g[a, d] + g[f, b] - g[f, d])
                for a, f, b, d in product(range(12), repeat=4)
            ]
        )
        assert abs(vals.max() - (1 + 3 / sqrt(5))) < 1e-12
        assert np.count_nonzero(abs(vals - vals.max()) < 1.0e-12) == 960
        s = sign * c.S
        goal = c.UNIT + s / sqrt(5)
        np.testing.assert_allclose(
            v * (c.UNIT + s / 3) + (1 - v) * 2 * s / 5, v * goal, rtol=0, atol=1e-14
        )
        local = (1 - e) * (c.UNIT + s / 3) + e * 2 * s / 5
        np.testing.assert_allclose(np.abs(local - goal), e, rtol=0, atol=1e-14)
        # Maximize one side row by row, independently of the enumeration.
        y = np.array(list(product((-1, 1), repeat=6)))
        scores = np.abs(y @ (c.UNIT + 3 * s)).sum(axis=1)
        assert sorted(scores) == [24] * 12 + [36] * 52


def test_phase_choices_are_preparations():
    arms = {k: arm for k, arm in runs.load() if k.startswith("202612564-")}
    found = []
    for key, event, origin, ref in runs.references():
        if key not in arms:
            continue
        found.append(origin)
        assert event["homes"] == [9, 18] and event["write"] == 3
        trial = arms[key]
        for arm in (ref, trial):
            np.testing.assert_array_equal(arm[1]["lab"][2, [9, 18], 0], [18, 9])
            np.testing.assert_array_equal(
                runs.front._words(arm[0])[2, [9, 18], 0], [58, 22]
            )
        assert ref[2][2, [9, 18]].tolist() == [-1, -1]
        assert trial[2][2, [9, 18]].tolist() == ([-1, 1] if origin == 0 else [1, -1])
    assert sorted(found) == [0, 18]
