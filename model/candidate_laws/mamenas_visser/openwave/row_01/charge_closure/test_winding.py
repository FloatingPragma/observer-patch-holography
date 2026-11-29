"""Physical counterexamples and negative controls for the OW-01 winding reader."""
import cmath
import copy
import json
import math

import numpy as np
import pytest

from . import headline
from .measure import law
from .retention_headline import validate_regions


def coherent(n):
    spin = 1j*law.hat(n)
    return (spin@spin+spin)/2


def test_coherent_identity_checks_native_cartesian_realization():
    rng = np.random.default_rng(910499)
    for _ in range(100):
        a,b,c = [headline.unit(v) for v in rng.normal(size=(3,3))]
        direct = np.trace(coherent(a)@coherent(b)@coherent(c))
        z = headline.spherical_amplitude(a,b,c)
        assert abs(direct-z**2) < 1e-14
        assert abs(headline.spherical_amplitude(c,b,a)-z.conjugate()) < 1e-14


def test_negative_axis_disk_and_zero_are_refused():
    assert headline.branch_arc(-1+1e-4j,1e-3) is None
    assert headline.branch_arc(0j,1e-3) is None
    assert headline.branch_arc(1j,1e-3) is not None


def test_regional_boundary_can_hide_a_degree_one_filling():
    # A disk with constant north boundary. Four equatorial directions and
    # one south pole insert degree +1 without altering its boundary samples.
    pole, south = (0,0,1),(0,0,-1)
    equator = [(1,0,0),(0,-1,0),(-1,0,0),(0,1,0)]
    bubble = []
    for j,u in enumerate(equator):
        v = equator[(j+1)%4]
        bubble.extend(((south,u,v),(u,pole,pole),(u,pole,v)))
    area = sum(cmath.phase(headline.spherical_amplitude(*f)) for f in bubble)/math.tau
    collapsed = sum(cmath.phase(headline.spherical_amplitude(pole,pole,pole)) for _ in bubble)
    assert abs(area-1) < 1e-14 and collapsed == 0


def test_source_identity_depends_on_the_cyclic_orientation():
    data = headline.load_counts(headline.HERE/"counts.json.gz")
    packet = next(p for p in data["packets"] if p["visit"]==0 and p["arm"]=="native_plus")
    def decode(p):
        return headline.decode(p,data["faces"],data["open_cap"])
    original = decode(packet)
    altered = copy.deepcopy(packet)
    for x,y in altered["cyclic"]:
        y.reverse()
    assert original["max_square_residual_in_error_radii"] <= 1
    assert decode(altered)["max_square_residual_in_error_radii"] > 1
    assert decode(altered)["cyclic_winding"]["integer"] == -2


def test_two_stations_resolve_the_counterexamples_and_keep_the_dark_faces():
    initial = json.loads((headline.HERE/"results.json").read_text())["readings"]
    continued = json.loads((headline.HERE/"retention_results.json").read_text())["readings"]
    for word in (731011,731012):
        for station in (910401,910402):
            panel = {(r["arm"],r["visit"]):r for r in initial if r["word"]==word and r["station"]==station}
            assert [panel["native_plus",i]["cyclic_winding"]["integer"] for i in (35,36,37)] == [1,0,1]
            assert panel["native_plus",22]["cyclic_winding"]["integer"] is None
            assert panel["native_plus",22]["axis_degree"]["integer"] == (0 if word==731011 else 1)
            assert panel["native_plus",90]["refined_directions"] == {"level":3,"winding":2}
            assert panel["without_commutator",90]["cyclic_winding"]["integer"] == 2
            assert panel["supplied_unit",0]["cyclic_winding"]["integer"] == 1
            assert panel["uniform_linear",0]["axis_degree"]["integer"] is None
            for arm, tick in (("fresh_full",20),("fresh_cut",30)):
                later = {r["visit"]:r for r in continued
                         if r["word"]==word and r["station"]==station and r["arm"]==arm}
                assert [later[i]["cyclic_winding"]["integer"] for i in (0,3)] == [1,0]
                assert [later[i]["axis_degree"]["integer"] for i in (0,tick)] == [1,0]


def test_a_reversed_cap_face_breaks_the_claimed_closed_surface():
    data = headline.load_counts(headline.HERE/"retention_counts.json.gz")
    validate_regions(data["mesh"],data["regions"],data["faces"])
    regions = copy.deepcopy(data["regions"])
    regions["north"][0][1] *= -1
    with pytest.raises(ValueError,match="open boundary"):
        validate_regions(data["mesh"],regions,data["faces"])
