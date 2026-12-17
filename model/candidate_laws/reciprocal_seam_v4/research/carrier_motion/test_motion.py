"""Independent spectral, archived, kinematic and measured checks."""

import json
import math
from fractions import Fraction
from itertools import combinations, pairwise

import networkx as nx
import numpy as np

from model.executable_model.carrier import CELL_SEAMS

from . import contrast, flight, registration, survey, tracks
from .registration import GUIDE, HERE


def saved(name):
    return json.loads((HERE / f"{name}.json").read_bytes())


def same(a, b):
    if isinstance(a, dict):
        assert a.keys() == b.keys()
        for key, x in a.items():
            same(x, b[key])
    elif isinstance(a, list):
        for x, y in zip(a, b, strict=True):
            same(x, y)
    elif isinstance(a, float):
        assert abs(a - b) < 2e-10
    else:
        assert a == b


def test_archive_and_compensation():
    scan = registration.scan()
    same(json.loads(json.dumps(scan)), saved("registration"))
    assert [len(row["cases"]) for row in scan] == [0, 2, 4, 12]
    assert [
        (row["level"], c["root"])
        for row in scan
        for c in row["cases"]
        if c["rank"] == 3
    ] == [(2, 152), (3, 726), (3, 809)]
    _, g, links, words = registration.source(2)
    assert [links[e][1] for e in pairwise(GUIDE)] == [25, 24, 23, 4]
    assert [(links[x, y][0], links[y, x][0]) for x, y in pairwise(GUIDE)] == [
        (2, 1),
        (2, 0),
        (3, 10),
        (1, 2),
    ]
    for i, j in pairwise(GUIDE):
        assert (words[i, j] >> 4) == (words[j, i] >> 4) == 1
        disconnected = nx.restricted_view(g, [], [(i, j), (j, i)])
        assert not nx.has_path(disconnected, i, j)
    # Check the entire exterior divergence on every shifted launch.
    for i in GUIDE:
        sys = flight.apparatus(i, 1)
        fields = dict(zip(sys.edges, sys.fluxes[0], strict=True))
        fields.update({(j, 158): 1 for j in (146, 153, 159)})
        assert all(g.has_edge(*e) for e in fields)
        charges = {
            j: sum(fields.get((j, k), 0) - fields.get((k, j), 0) for k in g[j])
            for j in g
        }
        assert {j: x for j, x in charges.items() if x} == {
            146: 1,
            158: -3,
            159: 1,
            i: 1,
        }


def test_same_slow_band_without_coordinates():
    frame = registration.eigenframe()
    p = flight.spectrum()
    rates = np.einsum("iab,jba->ij", p, p - p.conj()).real
    np.testing.assert_allclose(frame @ frame.T, rates, atol=1e-12)
    np.testing.assert_allclose(rates @ rates, 4 * rates, atol=1e-12)
    g = nx.Graph(CELL_SEAMS)
    adjacency = nx.to_numpy_array(g, nodelist=list(range(12)))
    np.testing.assert_allclose(adjacency @ rates, np.sqrt(5) * rates, atol=1e-12)
    plus = np.einsum("iab,jba->ij", p, p).real
    np.testing.assert_allclose(plus, ((1 + rates) / 2) ** 2, atol=1e-12)
    for u, v in combinations(range(12), 2):
        assert (
            abs(
                rates[u, v]
                - [1, 1 / np.sqrt(5), -1 / np.sqrt(5), -1][
                    nx.shortest_path_length(g, u, v)
                ]
            )
            < 1e-12
        )


def test_sector_and_charts():
    data = flight.run()
    same(data, saved("flight"))
    # Reversing the chart at every arrival to match the outgoing mouth
    # would turn this zero into a unit probability conditional on arrival.
    ray = data["origins"]["152"]["stations"]["288"]["axes"][1]
    assert ray["minus"][1] == 0 and ray["plus"][1] == ray["arrival"]
    assert set(data["origins"]["152"]["axes"]).isdisjoint(
        data["origins"]["153"]["axes"]
    )
    # A reference that has lost phase coherence cannot recover signed responses.
    p = flight.spectrum()
    np.testing.assert_allclose(
        np.diagonal(p - p.conj(), axis1=1, axis2=2), 0, atol=1e-13
    )


def test_two_station_survey_and_normal():
    d = survey.report()
    same(json.loads(json.dumps(d)), saved("survey"))
    assert d["alignment_bounds"]["per_step_cross_check"] < 0.00113
    assert d["alignment_bounds"]["from_common_address"] < 0.0045
    assert d["map_max_error"] < 1e-11 and d["fifth_error"] < 1e-11
    for row in d["panels"].values():
        assert row["errors"]["third_singular_lower"] > 0.078
        assert row["errors"]["range_error"] < 0.0012
    c = 1 / math.sqrt(5)
    a = (1 + c) / 2
    target = [[1, a, 0, -1], [a, a, a / 2, -a], [0, a / 2, a, 0], [-1, -a, 0, 1]]
    np.testing.assert_allclose(d["step_gram"], target, atol=1e-12, rtol=0)
    assert abs(d["step_gram_determinant"] - (1 - c) / 40) < 1e-12
    height = math.sqrt((1 - c) / 8)
    assert abs(d["normal_prediction_abs"] - height) < 1e-12
    np.testing.assert_allclose(d["normal_read"], [0, 0, -height, 0], atol=1e-12)
    assert d["possible_links"] == list(pairwise(GUIDE))
    for i, j in combinations(range(5), 2):
        if j > i + 1:
            assert d["distances"][i][j] > 1.31
    for trial in d["terminal"].values():
        assert trial["max_velocity_error"] < 1e-11
        assert trial["max_position_error"] < 1e-11


def test_fifth_site_control_detects_reversed_setting():
    data = survey.read()
    x, _, _, _ = survey.recover(data, 152)
    # Mutate only a held result, preserving normalization and the other arm.
    trial = data["origins"]["152"]["stations"]["153"]["axes"][0]
    trial["plus"][2], trial["minus"][2] = trial["minus"][2], trial["plus"][2]
    y, _, _, _ = survey.recover(data, 152)
    np.testing.assert_allclose(x[:4], y[:4])
    assert np.linalg.norm(y[4] - x[4]) > 0.4
    assert np.linalg.norm((y[4] - y[3]) + (y[1] - y[0])) > 0.4


def test_spectrum_of_range_and_clock():
    data = contrast.motion()
    same(data, saved("contrast"))
    assert len(data["optimal"]) == 10
    assert data["largest_error"] < 1e-11
    assert data["clock"]["residual"] < 1e-12
    d = float(Fraction(1, 216))
    w = math.hypot(math.pi / 4, d)
    assert abs(data["clock"]["parameter"] + 2 * w / math.log((w + d) / (w - d))) < 2e-10
    assert data["clock"]["equal_weights_control_gap"] == 0


def test_monitored_and_free():
    data = tracks.run()
    same(data, saved("tracks"))
    p = data["isolated_transfer_plus_phase"][0]
    a, b = [data["runs"][str(i)] for i in (152, 153)]
    assert a["support"] == [0, 4, 7, 10, 13]
    assert b["support"] == [4, 3, 2, 1, 0]
    assert a["paths_at_first_far"] == 15 and b["paths_at_first_far"] == 5
    for r in (a, b):
        assert abs(r["first_far"]["probability"] - p**4) < 1e-12
        for k in (
            "max_path_probability_error",
            "velocity_discrepancy",
            "position_discrepancy",
            "max_free_probability_error_through_29",
        ):
            assert r[k] < 1e-11
        assert r["tv_at_29"] > 0.19
    assert a["free_versus_monitored_TV_at_first_far"] > 0.38
    bank = survey.read()["origins"]
    assert bank["152"]["reverse_order_first"] == [0, 1, 2, 3, 4]
    assert bank["153"]["reverse_order_first"] == [13, 10, 7, 4, 0]


def test_colour_record_and_asymmetric_calendar():
    # The most direct way to read the two clocks is to observe the same
    # matched crossing at its two ends, including the prior wait writes.
    v = tracks.monitored(152, 13)
    first = next(path for path in v if path[-1] == 4)
    assert [t for t, (i, j) in enumerate(pairwise(first), 1) if i != j] == [
        4,
        7,
        10,
        13,
    ]
    assert first.count(0) == 4 and first.count(4) == 1
    assert abs(sum(v.values()) - 1) < 1e-12


def test_frame_from_colour_without_geometry():
    data = survey.read()
    a, da, _, _ = survey.recover(data, 152)
    b, db, _, _ = survey.recover(data, 153)
    # Drop all spatial information. Retain only the two calibration
    # sites and the spectra of the two opposite deliveries.
    del data["guide"]
    for bank in data["origins"].values():
        for site in list(bank["stations"]):
            if site not in ("152", "153"):
                del bank["stations"][site]
    r = survey.exchange(data, 152, 153)
    s = survey.exchange(data, 153, 152)
    np.testing.assert_allclose(r @ s, np.eye(3), rtol=0, atol=1e-11)
    np.testing.assert_allclose(da @ r, db, rtol=0, atol=1e-11)
    np.testing.assert_allclose((a - a[0]) @ r, b - b[0], rtol=0, atol=1e-11)
    # Reversing just one of the transfer signs corrupts the calibration.
    reading = data["origins"]["152"]["stations"]["153"]["axes"][0]
    reading["plus"][5], reading["minus"][5] = reading["minus"][5], reading["plus"][5]
    assert np.linalg.norm(survey.exchange(data, 152, 153) @ s - np.eye(3)) > 0.5
