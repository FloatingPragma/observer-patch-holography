"""Independent meter, site and many-occupant controls on the same address contact."""

from collections import Counter
from itertools import combinations_with_replacement, product
from math import cos, pi

import numpy as np
import pytest
from scipy.linalg import expm

from ...dynamics import RATE
from ..charged_words.words import N
from ..turn_pairs import store
from . import certificate, contact, impulse, occupied, partner, ramp, receiver, supply

M = RATE*(1-cos(pi/5))


def test_store_and_all_rejected_work():
    r = supply.sample()
    assert len(r["survey"]["hits"]) == 171
    for x in r["rows"]:
        assert (x["range"], x["count"]) == (16, 1024)
        assert x["interval"][0] < M < x["interval"][1]
        assert abs(x["price"]-M) < 1e-10 and x["width"] < 1e-5
        assert .59 < x["kept"] < x["transfer"] < .61
        assert x["transfer"]-x["kept"] == pytest.approx(sum(k["probability"] for k in x["refused"]))
        assert x["rejected"] > .001 and x["switch"] > .001
        assert x["raw"] > x["price"] > store.displacement(x["range"])
        assert abs(x["central"]+1) < 1e-10
        h = contact.price()
        if x["hole"]:
            h = h.T
        sharp = (h, np.eye(N)[:, 0])
        y = store.expose(sharp, x["range"], x["count"])
        assert abs(x["transfer"]-y["success"]) < 1e-11
        assert abs(x["switch"]-y["switch"]) < 1e-11


def test_forecast_and_work_of_undoing_the_impulse():
    r = impulse.sample()
    assert r["cooling"]["accepted"] > .0006
    assert abs(r["cooling"]["price"]-M) < 1e-11
    for key, value in (("rest", M), ("speed2", (RATE/3)**2), ("inertia", M/(RATE/3)**2)):
        a, b = r["model"][key]
        assert a < value < b
    check = receiver.compare(r)
    for k in ("forward", "reverse"):
        y = check[k]
        assert abs(y["inputs"]-M) < 1e-12 and abs(y["kick"])+abs(y["residual"]) < 1e-11
        assert abs(y["undo"]+2*M*y["transfer"]) < 1e-11
        a, b = r["prediction"][k]
        assert a < y["plus"] < b
    assert check["forward"]["plus"]-check["reverse"]["plus"] > .69
    with pytest.raises(ValueError):
        receiver.compare(dict(r, count=2))
    with pytest.raises(ValueError):
        impulse.energy(np.ones((5, 3))*.5, .01)


def test_filled_motion_and_reversed_impulse():
    r = occupied.sample(dict(range=16, count=1024))
    a, b = r["model"]["rest"]
    assert a < M < b and b-a < .002
    for row, hand in zip(r["held"], (1, -1), strict=True):
        small = receiver.read(hand)
        for flag, name in zip(row, ("transfer", "plus"), strict=True):
            left, right = flag["means"]
            assert left > 50 and abs(right-left-small[name]) < 1e-8
            assert abs(flag["difference"]-small[name]) < r["error"]


def test_neutral_partner_price_at_the_reached_address():
    r = partner.sample(dict(range=16, count=1024))
    assert r["gap"][0] < RATE-M < r["gap"][1]
    assert r["contrast"]["upper"] < .007
    assert r["control"]["upper"] > .86
    for row in r["held"]:
        a = row["actual"]
        d = (6*a["field"]+9)/108
        assert abs(sum(a["switches"])-d*a["upper"]) < 1e-10
        assert row["interval"][0] < a["upper"] < row["interval"][1]
    with pytest.raises(ValueError):
        partner.infer([[0, 0]]*3, 10, 1.)


def test_common_ramp_and_integer_check():
    data = ramp.run()
    assert ramp.run(32)["misses"] > 8.
    assert data["count"] == 7680
    assert data["sharp_misses"] > 1183 and data["returned"] > 2908
    assert data["misses"] < float(certificate.check()) < 1e-10
    assert 0 < data["excess"] < 2e-10
    assert abs(ramp.cycle()["net"]-ramp.cycle(hand=-1)["net"]) < 1e-9
    assert ramp.cycle()["net"] > 513
    assert abs(ramp.cycle(0)["net"]) < 1e-12


def test_short_ramp_against_unreduced_address_matrices():
    steps = 3
    # Compare one representative of each pitch type and its multiplicity.
    counts = Counter(tuple(sorted(abs(x) for x in p)) for p in
                     product((0, 1, -1, 2), repeat=3))
    missed = 0.
    z = np.eye(2*N)[:, N:]
    h0 = contact.release((0.,)*3)
    for corner in combinations_with_replacement(range(3), 3):
        h = contact.release(np.array(corner)*pi/2)
        x = z
        for j in range(steps):
            a = ramp.turn((j+.5)/steps)
            x = expm(-1j*(a*h+(1-a)*h0)) @ x
        _, v = np.linalg.eigh(h)
        missed += counts[corner]*np.linalg.norm(v[:, N:].conj().T @ x)**2
    assert abs(missed-ramp.run(steps)["misses"]) < 1e-8
