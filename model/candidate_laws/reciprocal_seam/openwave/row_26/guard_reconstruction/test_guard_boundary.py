"""Independent quadratures and finite-clock checks for the two-birth area controls."""

import json
from fractions import Fraction
from itertools import combinations
from math import floor, log, pi

import numpy as np
import pytest
from scipy.integrate import quad

from model.candidate_laws.reciprocal_seam.openwave.row_26.guard_reconstruction import boundary as b


@pytest.mark.parametrize("amplitude", [-0.015, -2e-7, 0.0, 2e-7, 0.015])
def test_equal_volume_and_all_station_radii(amplitude):
    # Integrate the spatial line and volume elements directly. Larger amplitudes
    # make a missing reflection or a displaced interior compensator resolvable.
    r, w = b.RADIUS, b.WIDTH
    positions = json.loads((b.RIM / "receipt.json").read_bytes())["causal_survey"]["positions"]
    centre = positions[str(b.CENTER)]
    for xyz in positions.values():
        length = b.squared_distance(centre, xyz)**0.5
        cuts = [v for v in (r-w, r, r+w, r+3*w) if v < length]
        dl = quad(lambda x: b.lapse(x, amplitude) - 1, 0, length, points=cuts)[0]
        assert abs(dl) < 1e-12
        assert b.lapse(length, amplitude) == 1
    dv = quad(lambda x: 4*pi*x*x*(b.lapse(x, amplitude)**3 - 1), r-w, r)[0]
    assert abs(dv) < 1e-10
    area = 4*pi*(r*b.lapse(r, amplitude))**2
    assert area / b.AREA == pytest.approx((1+amplitude)**(2/3), abs=3e-15, rel=0)


def test_both_ends_reject_zero_and_reversal_across_all_tick_phases():
    result = b.measure()
    assert b.matches(b.HERE / "boundary.json", result)
    arms = result["comparison_clock_readings"]
    for name, sign in (("contracting", -1), ("flat", 0), ("expanding", 1)):
        amplitude = sign * log(5) * float(b.HELD-b.ORDINARY) / b.AREA
        rate = (1 + amplitude)**(1/3)
        arm = arms[name]
        for field, ratio in (("boundary_ticks_minus_central_emission_count", rate),
                             ("centre_ticks_minus_boundary_emission_count", 1/rate)):
            counts = {floor(phase/100 + ratio*b.TICKS)-b.TICKS for phase in range(100)}
            assert arm[field] == [min(counts), max(counts)]
    assert [arms[n]["boundary_ticks_minus_central_emission_count"]
            for n in ("contracting", "flat", "expanding")] == [[-75, -74], [0, 0], [74, 75]]
    for sign, band in ((-1, [-101, -49]), (0, [0, 0]), (1, [49, 101])):
        assert b.source_count_forecast([0.5415051693, 0.5490739501], [0.5640189253, 0.5715916515], sign) == band
    unresolved = b.source_count_forecast([0, 1], [0, 1], 1)
    assert unresolved[0] < 0 < unresolved[1]


def test_station_at_the_intended_boundary_breaks_the_empty_shell():
    source = json.loads((b.RIM / "receipt.json").read_bytes())
    chart = source["causal_survey"]
    sites = {int(a): p for a, p in chart["positions"].items()}
    x, y, z = sites[b.CENTER]
    sites[0] = [x + b.RADIUS, y, z]
    with pytest.raises(ValueError, match="lies within"):
        b.survey(sites, source["owners"], chart["named_events"])


def test_native_clock_tree_recovers_every_directed_reply_and_the_added_wait():
    aperture = b.HERE.parent / "instrumented_survey" / "wide-readings.json"
    wide = json.loads(aperture.read_bytes())
    tree = b.measure()["five_clock_shutter_control"]
    edges = tree["exact_tree_edges_half_reply_units"]

    def distance(home, target, previous=None):
        if home == target:
            return 0
        for endpoints, length in edges.items():
            if home in endpoints:
                neighbour = endpoints.replace(home, "")
                if neighbour != previous:
                    suffix = distance(neighbour, target, home)
                    if suffix is not None:
                        return Fraction(length) + suffix
        return None

    names = "ABCDH"
    for arm in wide["replay"]["launches"]:
        home = names[arm["emitter_index"]]
        for mark in arm["remote"]:
            d = distance(home, names[mark["station_index"]])
            assert 2*d == mark["reply"] and 2*d+1 == mark["held_reply"]
    assert tree["withheld_ranges"]["BH"]["predicted_and_observed"] == "4"
    assert tree["withheld_ranges"]["DH"]["predicted_and_observed"] == "8"
    # A clock panel with a broad B-C interval can no longer identify H's limb.
    d = {p: distance(*p) for p in b.arrival_tree.CALIBRATION}
    bounds = {p: (v,v) for p,v in d.items()}
    bounds["BC"] = (0, 8)
    with pytest.raises(ValueError):
        b.arrival_tree.held_forecast(bounds)


@pytest.mark.parametrize(("mutation", "error"), [
    ("station", "different station"),
    ("duplicate", "Duplicate directed clock reading"),
    ("missing", "Incomplete directed clock survey"),
    ("negative_index", "Unknown clock station index"),
    ("tail_budget", "Wrong clock acquisition calibration"),
    ("shot_count", "Wrong clock acquisition calibration"),
    ("exposure", "Wrong clock acquisition calibration"),
    ("phase_lift", "Clock phase lift is unresolved"),
    ("hits", "disagree with quadrature counts"),
])
def test_clock_certificate_binds_the_named_observer_and_its_acquisition(monkeypatch, mutation, error):
    path = b.HERE.parent / "instrumented_survey" / "wide-readings.json"
    wide = json.loads(path.read_bytes())
    protocol = wide["replay"]
    banks = protocol["clock_banks"]
    reads = protocol["clock_reads"]
    if mutation == "station":
        banks[0]["station"], banks[1]["station"] = banks[1]["station"], banks[0]["station"]
    elif mutation == "duplicate":
        reads.insert(0, reads[0] | {"ordinary_reply_bounds": [-300, -299]})
    elif mutation == "missing":
        reads.pop()
    elif mutation == "negative_index":
        next(read for read in reads if read["sender"] == 4)["sender"] = -1
    elif mutation == "tail_budget":
        protocol["clock_per_bank_tail_budget"] = 0
    elif mutation == "shot_count":
        protocol["clock_shots_per_quadrature"] *= 2
    elif mutation == "exposure":
        protocol["local_exposure_per_field_appointment"] = 0.400001
    elif mutation == "phase_lift":
        bank = banks[0]
        bank["hits"][-1] = bank["hits"][-2]
        bank["elapsed_bounds"][-1] = bank["elapsed_bounds"][-2]
    elif mutation == "hits":
        banks[0]["hits"], banks[1]["hits"] = banks[1]["hits"], banks[0]["hits"]
    monkeypatch.setattr(b.arrival_tree, "load", lambda _: wide)
    manifests = {f"level202-r{k}": v for k, v in wide["manifests"].items()}
    with pytest.raises(ValueError, match=error):
        b.arrival_tree.report(path, wide["archive"]["owners"], manifests)


def test_waited_clock_rank_needs_the_local_event_ties():
    # Form a corner of the broader clock box that independently varies all
    # ten pair ranges, dropping common hands and zeros. Its negative Gram
    # direction checks why the shared events enter the rank certificate.
    wide = json.loads((b.HERE.parent/"instrumented_survey"/"wide-readings.json").read_bytes())["replay"]
    zeros = [bank["elapsed_bounds"][0] for bank in wide["clock_banks"]]
    readings = {(v["sender"],v["receiver"]): v["held_reply_bounds"] for v in wide["clock_reads"]}
    coefficients = np.array([1., 1., -3., 0., 1.])
    d2 = np.zeros((5, 5))
    for i, j in combinations(range(5), 2):
        lo = max(readings[a,c][0]-zeros[a][1] for a,c in ((i,j),(j,i))) / 0.8
        hi = min(readings[a,c][1]-zeros[a][0] for a,c in ((i,j),(j,i))) / 0.8
        d2[i,j] = d2[j,i] = (hi if coefficients[i]*coefficients[j] > 0 else lo)**2
    gram = (d2[0,1:,None]+d2[None,0,1:]-d2[1:,1:])/2
    assert np.linalg.eigvalsh(gram)[0] < 0
