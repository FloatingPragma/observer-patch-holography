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


def load_tape():
    return json.loads((aliases.HERE/"flight.json").read_bytes())


def assign_totals(panel, values):
    panel["counts"] = values
    panel["counts_by_birth_branch"] = [
        [v//4 + int(i<v%4) for v in values] for i in range(4)]


def test_derive_clock_and_radius_from_raw_tape():
    receipt = load_tape()
    expected = aliases.fixed_calibration(receipt)
    assert expected[2] is not None
    # A rewritten display result must not alter any input to the scan.
    receipt["uniform_probability_radius_upper"] = -100.
    receipt["clock"][0]["elapsed"] = [37, 39]
    receipt["timer"]["mean_programmed_duration"] = [8, 10]
    assert aliases.fixed_calibration(receipt) == expected

    receipt["clock"][0]["transferred"][1][1] = 0
    assert aliases.reconstruct(receipt, "printed") == {"status": "neutral clock unresolved"}
    receipt["clock"][0]["transferred"][1][1] = receipt["shots_per_panel"] + 1
    with pytest.raises(ValueError, match="exceed"):
        aliases.reconstruct(receipt, "printed")


def test_changed_preparation_and_consistently_relabelled_six_owner_path():
    receipt = load_tape()
    receipt["words_sha256"] = "0"*64
    with pytest.raises(ValueError, match="preparation"):
        aliases.reconstruct(receipt, "printed")
    receipt = load_tape()
    for key in ("weigh", "late", "electric_control"):
        panel = receipt["plates"]["printed"]["observations"][key]
        panel["path"] = [a+100 for a in panel["path"]]
        panel["source"] = panel["path"][2]
    with pytest.raises(ValueError, match="source, path"):
        aliases.reconstruct(receipt, "printed")


def test_negative_gain_and_incompatible_six_owner_words():
    receipt = load_tape()
    panels = receipt["plates"]["printed"]["observations"]
    shots = receipt["shots_per_panel"]
    l2, v4 = aliases.commutator_witness()
    p = np.abs(expm(-2.3j*(-l2/2 + v4/4))[:, 2])**2
    counts = np.rint(shots*p).astype(int).tolist()
    counts[np.argmax(p)] += shots-sum(counts)
    assign_totals(panels["electric_control"], counts)
    finding = aliases.reconstruct(receipt, "printed")
    [(lo, hi)] = finding["signed_gain"]
    assert finding["status"] == "bounded" and lo < -1 < hi < 0

    assign_totals(panels["weigh"], [0,0,0,0,0,shots])
    finding = aliases.reconstruct(receipt, "printed")
    assert finding["status"] == "incompatible fixed-dwell counts" and finding["signed_gain"] == []


def test_closed_singleton_empty_region_and_finite_kernel_inputs():
    assert aliases.scan([0,0,100,0,0,0], 100, F(0), (F(1),F(1)), [(F(0),F(0))],
                        aliases.WIDTH) == [(F(0),F(0))]
    assert aliases.scan([0,0,100,0,0,0], 100, F(0), (F(1),F(1)), [], aliases.WIDTH) == []
    assert aliases.signed_regions([(-1,0), (0,1)]) == ("compatible with zero gain", [(-1,1)])
    assert aliases.signed_regions([(-2,-1), (1,2)]) == ("gain sign unresolved", [(-2,-1), (1,2)])
    for value in ([], [float("nan")], [float("inf")], [[1.]]):
        with pytest.raises(ValueError, match="numeric domain"):
            aliases.free_probabilities(value)
