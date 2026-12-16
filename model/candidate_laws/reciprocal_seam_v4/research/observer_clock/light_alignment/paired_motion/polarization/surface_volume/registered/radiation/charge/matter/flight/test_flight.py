"""Check both signs of propagation, the admissible states and the calibration."""

import numpy as np
import pytest
from flint import arb

from .... import read
from .. import plane
from . import arrival, certify, electric, flux, moving


@pytest.mark.parametrize("side,low,high,weight,contrast", (
    (3, "1.0802", "1.1903", ".2769", ".0689"),
    (4, ".8051", ".9291", ".1630", ".0276"),
    (5, ".5949", ".7635", ".0585", ".0050"),
))
def test_lateral_groups_at_shared_field_price(side, low, high, weight, contrast):
    result = moving.bounds(side)
    assert arb(low) < result["work"][0] < result["work"][1] < arb(high)
    assert result["weight"] > arb(weight)
    assert result["signed_return"] > arb(contrast)
    assert result["at_zero_max"] < arb(".00025")
    limits = {3: (".4590", ".3058", ".1917"),
              4: (".1855", ".1327", ".0990"),
              5: (".0372", ".0149", ".0015")}
    for mode, bound in zip(("transverse", "mixed", "linear"), limits[side], strict=True):
        assert result["residual_min"][mode] > arb(bound)
    assert result["squared"][0] < result["free"]**2 < result["squared"][1]
    pitch = 2*np.pi/side
    u, v, r, _ = plane.horizontal(pitch, 0)
    assert abs(float(result["free"])**2-u*u-v*v-r*r) < 1e-12
    assert min(result["image_floors"]) > result["work"][1]


def test_no_certificate_on_unchecked_size():
    with pytest.raises(ValueError):
        moving.bounds(6)


@pytest.fixture(scope="module")
def pilot():
    value = flux.pilot()
    assert value[0] < 2/3 < value[1]
    return value


@pytest.mark.parametrize("n", (4, 3))
def test_spectroscopy_predicts_displaced_returns(n, pilot):
    data = arrival.solve(n)
    for (q, rail), record in data.items():
        paths = record["paths"]
        rates = record["rates"]
        assert abs(sum(rates)-1) < 1e-11
        active = (rail == int(q < 0))
        for setting, path in paths.items():
            time, sign, offset = setting
            assert min(path.values()) >= -1e-10
            assert abs(sum(path.values())-path["raw"]-1) < 1e-10
            if offset and time:
                if active and sign == offset:
                    assert path["accepted"] > .82 and path["raw"] > .82
                else:
                    assert path["accepted"] < .05 and path["raw"] < .05
        assert abs(paths[0, 1, 1]["accepted"]-paths[0, 1, -1]["accepted"]) < 1e-10
        assert abs(paths[1, 1, 1]["accepted"]-paths[1, -1, -1]["accepted"]) < 1e-10
        for home in record["records"].values():
            assert np.max(abs(home["scan"]/read.TRIALS-rates)) < read.ERROR/2
            if active:
                report = arrival.dispersion(n, record["bins"], home["scan"], pilot)
                assert np.all(report["field"].prod(axis=1) > 0)
                assert report["field"][0, 1] < 0 < report["bare"][0, 0]
            else:
                with pytest.raises(ValueError):
                    arrival.dispersion(n, record["bins"], home["scan"], pilot)
            for s, trial in home["returns"].items():
                assert abs(trial["seen"]-paths[s]["accepted"]) < read.ERROR/2
                assert abs(trial["seen"]-trial["forecast"]) < trial["radius"]


@pytest.mark.parametrize("n,threshold", ((4, .41), (3, .54)))
def test_unconditional_gauss_reader_and_integrated_current(n, threshold):
    values = np.arange(-2, 3)
    for q, (parts, readers) in electric.solve(n).items():
        for path in parts:
            assert np.max(abs(path["before"]-path["frozen"])) < 1e-12
            change = values @ (path["after"]-path["before"])
            assert np.max(abs(change-path["inward"].sum(axis=0))) < 1e-10
            assert q*(change[0]-change[1]) > .01
        for home in readers.values():
            for step, record in home.items():
                target = values @ (parts[0][step]+parts[1][step])
                expected = -3*(target-q*parts[0][step].sum(axis=0)/n)
                assert np.max(abs(record["outward"]-expected)) < record["field_radius"]
                assert np.max(abs(record["charge"]-target)) < record["radius"]
                charge = q*record["charge"]
                if step == "after":
                    assert min(charge[0]-charge[1], charge[3]-charge[2]) > threshold
                    assert q*np.diff(record["outward"][:2])[0] > 3*threshold
                else:
                    assert np.ptp(charge) < 2*record["radius"]


@pytest.mark.parametrize("n,lower,upper", ((4, ".6643189", ".6643191"),
                                          (3, ".6641321", ".6641323")))
def test_excess_curvature_and_clock(n, lower, upper, pilot):
    bound = certify.certificate(n)
    levels, seen = flux.solve(n, pilot)
    for q, state in levels.items():
        assert abs(state["blank"]) < 1e-10
        assert abs(float(bound[q]["curvature"])-state["curvature"]) < 1e-8
        assert bound[q]["residual"] < arb("1e-10")
        for a, b in state["turns"].values():
            assert abs(a-b) < 1e-10
        if not q:
            continue
        assert arb(lower) < bound[q]["product"] < arb(upper)
        assert bound[q]["inferred"] > bound[q]["rest"]
        record = seen[q]
        rest = record["rest"]
        for u, t in flux.DRIVES:
            change = state["turns"][u][0]-levels[0]["turns"][u][0]
            for reading in record["at"][u].values():
                assert reading["increment"][0] < change < reading["increment"][1]
                assert reading["inferred"][0] > rest[1]
        # Independent boundary phase finite differences with a leading-error cancellation.
        secants = [2*(state["turns"][u][0]-levels[0]["turns"][u][0])/u**2
                   for u, _ in flux.DRIVES]
        assert abs((4*secants[1]-secants[0])/3-record["curvature"]) < .02
