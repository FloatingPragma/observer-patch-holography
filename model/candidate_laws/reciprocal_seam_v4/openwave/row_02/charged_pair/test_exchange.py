"""Intervention rates, charge paths and independent full-exchange checks."""

import json
from pathlib import Path

import numpy as np
import pytest

from ....runner import check
from . import emission, exchange, guide, modes, weigh

DATA = json.loads(Path(exchange.__file__).with_suffix(".json").read_bytes())
OPENING = json.loads(Path(emission.__file__).with_suffix(".json").read_bytes())


def test_complete_rates():
    check(exchange.read(), DATA)
    assert DATA["electron_rest_energy"] is None
    for panel, source in zip(DATA["panels"], OPENING["panels"], strict=True):
        assert panel["field"] == source["field"] and abs(panel["strict_odd"]-1) < 1e-12
        for arm, original in zip(panel["marked"], source["marked"], strict=True):
            assert arm["lower"] == original["lower"]
            assert abs(arm["registered"][1]-arm["half_rate"][1]) > .008
            for key, line in zip(("first", "second"), original["components"], strict=True):
                record = arm[key]
                yes, odd, driven, idle = record["yes_odd_cross_idle"]
                assert abs(yes-line["ports"][0][2][0]) < 2e-10
                assert yes > .00299 and 0 < odd < driven < yes and idle == 0
                assert record["odd"][1] < .00643
                assert .1971 < record["driven"][0] < record["driven"][1] < .1997
                assert record["idle"][1] < .00000034
    with pytest.raises(ValueError, match="Unresolved"):
        exchange.ratios(1e-10, [0])
    with pytest.raises(ValueError, match="exceeds"):
        exchange.ratios(.1, [.15])


def test_swap_write_and_dephasing_control():
    # Path transposition with the intervening vacancies restored.
    for f in (-1, 0):
        base = np.array(guide.fields(f))
        for gap in (1, 2, 7, modes.REACH):
            x, y = guide.X, guide.X+gap
            route = [*range(x, y), *range(y-2, x-1, -1)]
            for a, b in ((x, y), (y, x)):
                q = np.zeros(guide.N, int)
                q[a] = -3
                links = base+3*(np.arange(len(base)) < a)
                for j in route:
                    links[j] += q[j+1]-q[j]
                    q[j], q[j+1] = q[j+1], q[j]
                assert q[b] == -3
                assert np.array_equal(links, base+3*(np.arange(len(base)) < b))
        odd = weigh.strict(f)
        even = np.abs(odd)
        assert abs(exchange.odd(odd)-1) < 1e-12 and exchange.odd(even) < 1e-12
        # Same two sharp location probabilities with an unreversed which-way mark.
        sharp = np.tril(odd)
        assert abs(exchange.odd(sharp)+exchange.odd(odd-sharp)-.5) < 1e-12


def test_independent_pulse_and_sign_on_one_translation_cell():
    for panel in DATA["panels"]:
        profiles = list(modes.candidates(panel["field"], np.pi))
        x = guide.X
        p = [v[x:x+2]*np.sqrt(guide.CELLS) for v in profiles]
        transition = abs(np.vdot(p[0][0], p[1][0])-np.vdot(p[0][1], p[1][1]))**2
        for i, key in enumerate(("first", "second")):
            overlap = 0j
            for j in (0, 1):
                for r in modes.OFFSETS:
                    y = x+j+r
                    offset = (y-x)//2
                    overlap += (p[i][j, y].conjugate()*(-1.)**offset
                                * p[i][y % 2, x+j-2*offset])
            assert abs(overlap.imag) < 1e-12
            for arm in panel["marked"]:
                low, high = arm[key]["odd"]
                assert low < (1-overlap.real)/2 < high
                low, high = arm[key]["driven"]
                assert low < transition < high


def test_shared_contact_defect_equals_coincidence_output():
    for f in (-1, 0):
        lower, upper = modes.blocks(guide.increment(f))
        for left in (0, 1):
            order = [left, 1-left]
            charged = lower[np.ix_(order, order)]
            free = np.kron(charged, upper)[:, [1, 2]]
            difference = charged-free[[1, 2]]
            assert np.linalg.norm(difference-free[[0, 3]]) < 1e-14
            assert np.linalg.svd(difference, compute_uv=False)[1] < .00031
