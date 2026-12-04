"""Use exact de Sitter flights and independent receiver wait lengths to challenge the clock inference."""

import mpmath as mp
import pytest

from model.candidate_laws.reciprocal_seam.openwave.row_28.layer2_predictions import repeat_epoch as epoch


def test_repeat_epoch_receipt():
    assert epoch.matches(epoch.OUT, epoch.report())


def test_exact_vacuum_flight_and_identity_reader():
    with mp.workdps(35):
        wait, s = mp.mpf("0.03"), mp.mpf("2.33")
        for b in (mp.mpf("1"), mp.mpf("0.8"), mp.mpf("1.2")):
            z = (1+s)**b - 1
            expected = (1 + z*mp.exp(wait))**(1/b) - 1
            assert abs(epoch.received(wait, s, b, 0) - expected) < mp.mpf("1e-28")
        b = mp.mpf(1)
        assert abs(epoch.received(wait, s, b, epoch.OM) -
                   epoch.received(wait, s, b, epoch.OM, effective=True)) < mp.mpf("1e-28")


@pytest.mark.parametrize("redshift", [".295", "4"])
def test_direct_flights_converge_to_signed_second_derivative(redshift):
    with mp.workdps(32):
        s, b, matter = mp.mpf(redshift), mp.mpf(".98579"), mp.mpf(".3153")
        v = (1+s)**b
        drift = (v - mp.sqrt(matter*v**3 + 1-matter)) * (1+s)/(b*v)
        forecast = (1/b-1)*drift
        errors = []
        for h in map(mp.mpf, (".02", ".01")):
            difference = sum(epoch.received(t, s, b, matter) -
                             epoch.received(t, s, b, matter, effective=True) for t in (h, -h))
            errors.append(abs(difference/h**2-forecast))
        assert 0 < errors[1] < mp.mpf(".26")*errors[0]
        assert errors[1] < abs(forecast)*mp.mpf(".002")
