"""Independent paths, active records and checks of the pooling argument."""

from copy import deepcopy
from itertools import product
from math import log, pi

import numpy as np
import pytest
import sympy as sy

from . import free_centres as c
from . import free_paths as p
from . import free_pooling as pool
from . import free_reading as f
from . import free_recurrence as a
from .test_focus_range import gate
from .test_motion import same, saved

B = 1


def sight(t):
    z = gate(1, t)[:, B]
    return (z.conj() * z).real


def test_every_exit_and_clock():
    pred = pool.make()
    same(pred, saved("free_predictions"))
    raw = saved("free_pool")
    data = saved("free_landings")
    for t, row in enumerate(pred["sighting_numerators"], 1):
        assert np.array_equal(row, sight(t) * pool.SCALE)
    for l in "CD":
        for t, edge, plus, minus in raw["receivers"][l]["visits"]:
            i, j = f.joint.index(edge)
            # A local probability difference computed without either phase.
            current = sight(t + 1)[j] - sight(t)[j]
            assert current == sight(t)[i] - sight(t + 1)[i]
            assert abs(current - (plus - minus) / f.N) < f.EPS
        for k, row in enumerate(data["sightings"][l], 1):
            assert abs(np.array(row) / c.SHOTS - sight(k)).max() < c.EPS
    result = c.make()
    same(result, saved("free_unconditional"))
    for record in result["active_intervals"].values():
        assert abs(record["interval"] - pi / (2 * log(4))) < 0.001
    assert max(result["D_to_C_max"].values()) < 0.00012
    for z in result["survey"].values():
        assert z["max_forecast_error"] < 0.000036
        assert z["period_min_singular"] > 0.0969
    u = sy.Matrix(
        np.stack([sight(t) @ a.survey() for t in f.CUTS]).astype(float)
    ).applyfunc(sy.Rational)
    assert u[1:, :].det() == -sy.Rational(61, 2048)


def test_paths_and_what_stays_identifiable():
    raw = saved("free_paths")["journal_and_site"]
    words = p.decode(raw["6"])
    assert words == {"000": "BFFF", "100": "BBAA", "110": "BBBC", "111": "BBBB"}
    # Mask 1 or mask 2 or mask 3 can be removed only at a loss of resolution.
    for j in range(3):
        patterns = {w[:j] + w[j + 1 :] for w in words}
        assert len(patterns) == 3
    report = p.make()
    same(report, saved("free_histories"))
    assert report["max_site_error"] < 0.00005
    for vals in report["terminal_6"].values():
        assert vals["max_velocity_difference"] < 0.00011
    wrong = deepcopy(raw["6"])
    wrong[-1]["100"], wrong[-1]["000"] = wrong[-1]["000"], wrong[-1]["100"]
    with pytest.raises(AssertionError):
        p.decode(wrong)


def test_coarse_histories_and_interference():
    # Propagate from the four disjoint exits at 6, grouping paths by
    # exactly the bits B writes. Check every bin, including empty words.
    raw = saved("free_paths")["journal_and_site"]
    labels = {"000": "F", "100": "A", "110": "C", "111": "B"}
    for stop in (6, 7, 8):
        columns = gate(6, stop) * gate(1, 6)[:, B]
        for pick, panel in zip(product((0, 1), repeat=3), raw[str(stop)], strict=True):
            marginal = np.zeros(9)
            for word, counts in panel.items():
                ids = [
                    f.r.NAMES.index(l)
                    for w, l in labels.items()
                    if all(x == "-" or x == y for x, y in zip(word, w, strict=True))
                ]
                v = columns[:, ids].sum(axis=1)
                law = (v.conj() * v).real
                assert max(abs(np.array(counts) / c.SHOTS - law)) < c.EPS
                assert not np.array(counts)[law == 0].any()
                marginal += law
            if stop == 8 and pick[0]:
                assert np.array_equal(marginal[:2], [9 / 32, 9 / 32])
                assert np.array_equal(sight(8)[:2], [1 / 32, 17 / 32])
            else:
                assert np.array_equal(marginal, sight(stop))
    # A diagonal phase-free mixture gives the wrong reading on the unprobed run.
    assert abs(sight(8)[0] - 9 / 32) == 0.25
