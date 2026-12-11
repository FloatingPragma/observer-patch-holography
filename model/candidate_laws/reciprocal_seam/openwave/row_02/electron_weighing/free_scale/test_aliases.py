import copy
import json
from fractions import Fraction as F

import numpy as np
import pytest
from scipy.linalg import expm

from . import aliases


def test_six_owner_probabilities_and_global_error_margin():
    l2, v4 = aliases.commutator_witness()
    angles = np.array([0., .5, 1., 9.5, 937.25, 8191.5, 8192.])
    expected = [np.abs(expm(-1j*t*l2/2)[:, 2])**2 for t in angles]
    np.testing.assert_allclose(aliases.free_probabilities(angles), expected,
                               rtol=0, atol=aliases.PROBABILITY_ERROR)
    with pytest.raises(ValueError):
        aliases.free_probabilities(np.array([8193.]))
    for sign in (-1, 1):
        rate = sign * F(3, 4)
        clock = F(23, 10)
        interval = aliases.wound_enclosure((rate-F(1,1000), rate+F(1,1000)),
                                          (clock-F(1,1000), clock+F(1,1000)))
        for j in (float(rate)-.001, float(rate)+.001):
            for t in (2.299, 2.301):
                p = np.abs(expm(-1j*t*(j*l2/2 + v4/4))[:, 2])**2
                assert all(a <= float(q) <= b for q,(a,b) in zip(p, interval, strict=True))


def test_unbounded_signed_gain_and_absent_wound_control():
    receipt = json.loads((aliases.HERE/"flight.json").read_bytes())
    for label, law in [("printed", F(1)), ("changed_charged_exchange", F(1,2))]:
        finding = aliases.reconstruct(receipt, label)
        assert finding["status"] == "bounded" and 100 < finding["absolute_gain_ceiling"] < 1250
        assert finding["free_range_counts"][0] > 1
        assert finding["free_range_counts"][1:] == [1, 1, 1]
        [(low, high)] = finding["signed_gain"]
        assert 0 < low < law < high and high-low < F(1,400)
    altered = copy.deepcopy(receipt)
    panels = altered["plates"]["printed"]["observations"]
    panels["electric_control"]["counts"] = panels["late"]["counts"]
    with pytest.raises(ValueError, match="four recorded births"):
        aliases.reconstruct(altered, "printed")
    panels["electric_control"]["counts_by_birth_branch"] = panels["late"]["counts_by_birth_branch"]
    assert aliases.reconstruct(altered, "printed") == {"status": "no high-gain exclusion"}
    panels["electric_control"]["clock_event"] = 0
    with pytest.raises(ValueError, match="common marked exposure"):
        aliases.reconstruct(altered, "printed")
