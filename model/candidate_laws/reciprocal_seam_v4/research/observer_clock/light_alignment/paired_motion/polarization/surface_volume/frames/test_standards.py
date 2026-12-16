"""Check the charge and optical comparisons without the numerical frame inversion."""

import numpy as np
import pytest

from . import contact_check, standards


def test_measured_scales_and_aliases():
    result = standards.run()
    for home in result["homes"].values():
        guide = home["guide"]
        assert guide["exchange"][0] < np.pi/4 < guide["exchange"][1]
        assert guide["predicted"][0] < 1/36 < guide["predicted"][1]
        spread = []
        for length in standards.fringes.SIZES:
            record = home["panels"][length]
            n = length//128
            unit = 2*np.pi/length
            # Axial field frequencies from the six-neighbour update.
            def optical(j):
                return 2*np.arcsin(np.sqrt((1-np.cos(j*unit))/9))
            lab = np.diag([optical(2), 2*unit])
            moving = np.array([[(optical(4)+optical(1))/2, -1.5*unit],
                               [(optical(1)-optical(4))/2, 2.5*unit]])
            np.testing.assert_allclose(record["clocks"], [lab, moving], rtol=0, atol=1e-12)
            prices = []
            for winding, row in record["test"].items():
                measured = row["measured"]
                assert abs(measured["pitch"]-winding*unit) <= measured["pitch_error"]
                assert measured["transfer"][0] < 1/36 < measured["transfer"][1]
                # Eight inclined double steps. All four single steps and the
                # four remaining doubles have zero longitudinal projection.
                phi = unit*winding
                u = np.pi/64
                r = 8*u*np.sin(phi/2)**2
                v = 2*np.sqrt(3)*u*np.sin(phi)
                for key, bias in (("fixed", 1/36), ("changed", 1/(36*n))):
                    expected = np.sqrt(bias**2+r**2+v**2)
                    assert abs(row[key]["per_count"]-expected) < row[key]["error"]
                for key, name in (("one", "one"), ("calibrated", "matched")):
                    read = measured[name]
                    assert max(abs(read["squared"]-row[key]["squared"])-read["allowance"]) < 0
                assert max(measured["one"]["squared"]+measured["one"]["allowance"]) < 0
                prices.extend(np.sqrt(measured["matched"]["squared"]))
                if n == 8:
                    assert min(np.sqrt(row["fixed_price"]["squared"])) > .22
            spread.append(np.ptp(prices))
        assert spread[-1] < .000002 < spread[0]
        assert np.all(np.diff(spread) < 0)


def test_refuse_a_folded_translation():
    with pytest.raises(ValueError, match="spatial winding"):
        standards.read_pitch(dict(step=8, hits=standards.meter.TRIALS*np.array([[1., .5], [0., .5]])))
    with pytest.raises(ValueError, match="Unresolved translated"):
        standards.read_pitch(dict(step=8, hits=standards.meter.TRIALS*np.array([[.5, .5], [1., .5]])))


def test_zero_work_contacts():
    for home in contact_check.run()["homes"].values():
        for read, d in zip(home["readings"], (1/216, -3/216), strict=True):
            for name in ("contrast", "delay"):
                assert read[name][0] < d < read[name][1]
            assert read["reference"][0] < np.pi/4 < read["reference"][1]
        for interval in home["predicted"].values():
            assert interval[0] < 1/36 < interval[1]
        zero, two = home["readings"]
        assert zero["beat"][1] < two["beat"][0]
        with pytest.raises(ValueError, match="orientation"):
            contact_check.prices(two, zero)
        ab, bk = home["hits"][0].copy()
        with pytest.raises(ValueError, match="detuned"):
            contact_check.decode(bk, ab)
        bk[-1] = standards.meter.TRIALS//2
        with pytest.raises(ValueError, match="Missing sign"):
            contact_check.decode(ab, bk)
