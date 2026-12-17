"""Independent checks of the unlabeled two-channel response inversion."""

import json
from fractions import Fraction as Q

import pytest

from . import reach_depth as a
from . import seam_flight_audit as audit


def test_retained():
    d = a.make()
    assert d == json.loads((a.flight.HERE / "reach_depth.json").read_bytes())
    assert len(d["position"]["reserved"]) == 8
    assert d["position"]["six_signed_volume_if_matched"][1] < -3.42
    assert d["position"]["candidates"][3]["opposite"][1] < 6.6415
    assert d["position"]["direct"][0] > 6.6438
    assert d["variation_floor_big_square"] > 10**48
    assert d["variation_floor_big_fourth"] > 10**45


def test_blind_and_nonidentification():
    data = json.loads(a.flight.DATA.read_bytes())
    record = a.calibrate(data, "R")[0]
    r = data["trials"]["R"]["L"]["means"]
    data["trials"]["R"]["L"]["means"] = {
        str(i): v for i, v in enumerate(reversed(list(r.values())))
    }
    assert a.calibrate(data, "R")[0] == record
    data["trials"]["R"]["L"]["means"] = {str(i): r["even"] for i in range(6)}
    with pytest.raises(ValueError, match="unique"):
        a.calibrate(data, "R")


def test_deblur_shifted_splines():
    for x in (Q(3, 17), Q(-13, 31), Q(1, 2)):
        r = x * a.H + Q(7, 2)
        grid = [
            (
                audit.cardinal(j - x, j - x)[0],
                a.deblur(a.at(Q(7, 2) + a.H * j), Q(25, 8)),
            )
            for j in range(-7, 8)
        ]
        for k in range(4):
            y = a.total(a.at(w) * row[k] for w, row in grid)
            target = r * (r - Q(25, 8)) ** k
            assert y.lo <= target <= y.hi


def test_mismatched_fourth_and_separate_gains():
    # Independently synthesize a noiseless control using exact spline
    # enclosures, with unrelated square and fourth scales.
    rho = Q(13, 4)
    x, y = Q(3, 8), Q(7, 8)
    u, v = Q(1, 4), Q(3, 4)
    gain = Q(3, 5)
    grid = [Q(i, 8) for i in range(19, 44)]

    def pulse(t, z):
        return sum(audit.profile(t, rho**2 + z**2)) / 2

    def trace(t, s):
        m = pulse(t, y - x) + pulse(t, y + x)
        n = pulse(t, v - u) - pulse(t, v + u)
        return (m + s * gain * n) / 2

    data = []
    for s, h in [(-1, 7), (1, 3), (0, 11)]:
        data.append([a.at(h * trace(t, s) / 8) for t in grid])
    fit = a.recover(a.normal(grid, data, a.ZERO, Q(7, 2)), a.at(rho), Q(7, 2))
    for box, val in zip([*fit[0], *fit[1], fit[2]], (x, y, u, v, gain), strict=True):
        assert box.lo <= val <= box.hi
    assert not fit[0][0].meets(fit[1][0])
    assert fit[2].hi < 1
    # Interchanging the two fourth settings leaves every forecast fixed.
    swapped = fit[0], fit[1][::-1], *fit[2:]
    # d-c enters only through its square.
    assert a.forecast(fit, a.at(4)) == a.forecast(swapped, a.at(4))


def test_duplicated_followup_against_rational_cone_profile():
    data = json.loads((a.flight.HERE / "reach_depth.json").read_bytes())
    for j, (name, height) in enumerate([("X", Q(1, 2)), ("Y", Q(7, 8))]):
        row = data["duplicated_regular_followup"][name]
        assert row["fourth_index"] == j
        lo, hi = row["moment"]
        assert lo < height**2 < hi
        for shift, gain, scan in zip(
            (Q(0), 2 * height),
            (Q(5, 8), Q(7, 8)),
            row["signed_means_times_ten_million"],
            strict=True,
        ):
            r2 = Q(4) ** 2 + shift**2
            assert Q(21, 8) + Q(1, 32) - 2 * height - 6 * a.H > 0
            assert (Q(21, 8) + Q(1, 32) + 6 * a.H) ** 2 < r2
            assert (Q(43, 8) + Q(1, 32) - 6 * a.H) ** 2 > r2
            for m, z in enumerate(scan, 21):
                for v in audit.profile(Q(m, 8) + Q(1, 32), r2):
                    assert abs(gain * v - Q(z, 10**7)) < Q(6, 10**8)
