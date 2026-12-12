"""Check the two estimators on the measured signs and an independent smooth metric."""

from fractions import Fraction as Q
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
import pytest
from scipy.integrate import quad
from scipy.optimize import brentq

from model.candidate_laws.reciprocal_seam.openwave.row_26.operational_coarea.rotating_rim.return_area.lapse import (
    measure as m,
)

HERE = Path(__file__).parent
DATA = json.loads((HERE / "readings.json").read_bytes())


def test_birth_contrast():
    table = DATA["angular_chart"]
    for name, digest in table["sha256"].items():
        assert sha256((HERE.parent / name).read_bytes()).hexdigest() == digest
    flash = json.loads((HERE.parent / "listen.json").read_bytes())
    masks = json.loads((HERE.parent / "all.json").read_bytes())
    q = Q(31, 256)
    for case, events, panel in zip(
        table["panels"], flash["panels"], masks["panels"], strict=True
    ):
        assert (
            (case["home"], case["full"])
            == (events["home"], events["full"])
            == (panel["home"], panel["full"])
        )

        def accepted(when):
            r, t = map(Q, when["vacancy"])
            masses = []
            labels = []
            for a, b in zip(events["rows"], panel["rows"], strict=True):
                assert a["mask"] == b["mask"]
                if all(a["heard"]):
                    k = sum(a["mask"])
                    masses.append(q**k * (1 - q) ** (3 - k) * (1, r, t)[a["first"]])
                    labels.append(b)
            assert len(labels) == 4
            p = sum(
                w * b["mask"][0] for w, b in zip(masses, labels, strict=True)
            ) / sum(masses)
            values = np.asarray([b["loss"] for b in labels])
            return p, np.asarray([float(w / sum(masses)) for w in masses]) @ values

        p0, z0 = accepted(events["predictions"][0])
        p1, z1 = accepted(events["predictions"][2])
        assert p1 - p0 == Q(table["delta_p"])
        assert Q(table["regular_loss"]) == Q(225, 287) * (p1 - p0)
        assert all(z1 - z0 > 0.000759)
        np.testing.assert_allclose(
            z1 - z0, [f["high_minus_low"] for f in case["filters"]], rtol=0, atol=1e-9
        )


def test_shell_controls():
    cases = DATA["synthetic_shell_controls"]
    assert cases == m.controls()
    for tag, want in zip(cases, [1, 1, 0, -1, 1], strict=True):
        assert Q(tag["proper_mass"]) == Q(3, 100)
        for k in ["from_same_surfaces", "from_two_volumes"]:
            assert Q(tag[k]) == want * Q(3, 100)
        assert Q(tag["inward_release_at_8"]) == want * Q(3, 6400)
    assert Q(cases[0]["outer_P_T_O"][1]) < 0 < Q(cases[1]["outer_P_T_O"][1])
    assert cases[0]["inner_P_T_O"][2] != cases[-1]["inner_P_T_O"][2]


def smooth(strength, weight, ref):
    """Exact volumes in a finite-amplitude control geometry, no shell formulas."""
    c = 2.0

    def potential(r):
        return -1 / r if r >= c else -(3 - (r / c) ** 2) / (2 * c)

    def lapse(r):
        return np.exp(weight * strength * (potential(r) - potential(ref)))

    def spatial(r):
        return 1 - 2 * strength * (1 / r if r > c else r * r / c**3)

    def volume(R, optical):
        return quad(
            lambda r: r * r / (np.sqrt(spatial(r)) * lapse(r) ** (3 if optical else 0)),
            0,
            R,
            points=[c],
            epsabs=1e-12,
            epsrel=1e-12,
        )[0]

    out = []
    for R in [4.0, 8.0]:
        radii = [
            brentq(lambda x: volume(x, flag) - R**3 / 3, R - 1, R + 1, xtol=1e-14)
            for flag in (False, True)
        ]
        p, o = radii
        out.append([p * p, (p / lapse(p)) ** 2, (o / lapse(o)) ** 2])
    (pa, ta, _), (pb, tb, _) = out
    np.testing.assert_allclose(
        np.sqrt(pb * ta / (pa * tb)),
        lapse(np.sqrt(pb)) / lapse(np.sqrt(pa)),
        rtol=1e-14,
    )
    return np.array(out)


@pytest.mark.parametrize("weight,ref", [(1, 24), (0, 24), (-1, 24), (1, 8)])
def test_volume_and_clock(weight, ref):
    a, b = 4.0, 8.0
    eps = 1e-4
    da, db = (smooth(-eps, weight, ref) - smooth(eps, weight, ref)) / (2 * eps)
    pa, ta, oa = da
    pb, tb, ob = db
    # Independent release. In this metric an observer released from rest
    # has inward acceleration f*d(log N)/dr, whose derivative is weight/r².
    assert abs(m.weighted_flux(a, b, pa, pb) - 1) < 1e-7
    assert abs(m.weighted_flux(a, b, oa - pa, ob - pb) - weight) < 1e-7
    assert abs(m.angular_flux(a, b, ta - pa, tb - pb) - weight) < 1e-7
    if weight == 1 and ref == 24:
        assert ta < 0 < pa < oa and tb < 0 < pb < ob
