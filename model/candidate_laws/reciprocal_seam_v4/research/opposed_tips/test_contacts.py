"""Source, charge, spin, exchange and independent current checks."""

import numpy as np
import pytest

from ...dynamics import RATE
from ..charged_tip import tip
from . import contacts, controls, delay, push, sweep, terminals


@pytest.mark.parametrize("f", push.FIELDS)
@pytest.mark.parametrize("label", [4, 5])
def test_price_every_word(f, label):
    words = terminals.census(f, label)["words"]
    assert len(words) == 32
    for r in words:
        q = -3 if label == 5 else 0
        assert r["cuts"] == [q*k for k in r["word"]]
        assert r["edges"] == 164
        a, b = r["word"][1:4:2]
        assert r["excess"] == (a-b)*(q*q-2*f*q)


@pytest.mark.parametrize("f", push.FIELDS)
def test_signed_sum_and_dispersion(f):
    for j in range(3):
        a = contacts.axis(j)
        b = contacts.axis((j+1) % 3)
        c = contacts.axis((j+2) % 3)
        np.testing.assert_allclose(a @ b, 1j*c, atol=1e-14)
        np.testing.assert_allclose(a @ tip.release(f=f), tip.release(f=f) @ a, atol=1e-13)
    for p in [contacts.ORIGIN, (.2, -.3, .7), (0., np.pi, 0.)]:
        for label in (4, 5):
            r = contacts.audit(p, f, label)
            assert max(r["matrix_error"], r["spectral_error"]) < 1e-11
            if label == 4:
                assert abs(r["split"]-RATE*np.sqrt(contacts.spatial(p))) < 1e-11
        probes = list(contacts.signs(p))
        assert len(probes) == 10
        assert all(np.linalg.norm(s @ s-contacts.I) < 1e-12 for s in probes)
        v, bill = tip.cool(f=f)
        state = np.r_[v, 0*v]
        read = contacts.reading(state, p, f)
        assert abs(bill["price"]-read["price"]) < 1e-12
        h = contacts.release(p, f)
        assert np.linalg.norm(h-h.conj().T) < 1e-12
        want = bill["price"]**2+RATE**2*contacts.spatial(p)
        assert np.linalg.norm(h @ h @ state-want*state) < 1e-8
        assert abs(np.linalg.eigvalsh(h)[contacts.N]**2-want) < 1e-12


def test_native_and_exchange_controls():
    r = controls.audit()
    assert max(r["current"].values()) < 1e-12
    for item in r["offset"]:
        assert item["shift"] == pytest.approx(1/36)
        assert item["drift"] < 1e-10
        assert abs(np.diff(item["pair"])[0]) < 1e-12
        assert item["withdrawal"] < 0 < item["addition"]
    for item in r["delivery"]:
        assert .32 < item["ordinary"]-item["active"] < .34
    for item in r["reversal"]:
        assert item["negative"] == 90
        assert item["withdrawal"] < 0 < item["addition"]
        assert abs(item["addition"]-tip.cool(f=item["field"])[1]["price"]) < 1e-12
    ref, extra = r["exchange"]["records"]
    assert len(ref["words"]) == 20 and len(extra["words"]) == 15
    assert r["exchange"]["outside"] < 2e-9
    assert ref["active"]["distance"]+extra["active"]["distance"] < 1e-10
    assert ref["idle"]["distance"] < 1e-10
    assert extra["idle"]["distance"] > .85


def test_sites_independent_of_spin_reduction():
    for f in push.FIELDS:
        actual = sweep.oscillator(f, push.HOLD, 5)
        assert abs(actual-sweep.direct(f, push.HOLD, 5)) < 1e-12


def test_unfiltered_time_selection():
    for r in delay.replay():
        assert 4e-4 < r["kept"] < 6e-4
        assert len(r["losses"]) == delay.ROUNDS
        assert abs(sum(r["losses"])+r["kept"]-1) < 1e-12
        assert r["yield_error"] < 1e-12
        assert max(r["difference"], r["outside"], r["drift"]) < 1e-9
        assert abs(r["spatial"]-1) < 1e-12
        assert r["no_bridge"] == pytest.approx(1/6)
    with pytest.raises(ValueError, match="Calibrate"):
        delay.window(0, (.01, .1))
    u = np.diag(np.exp(1j*np.array([0., .2, -.4])))
    p, q = delay.series(u, 13)
    np.testing.assert_allclose(p, np.linalg.matrix_power(u, 13), atol=1e-13)
    np.testing.assert_allclose(q, sum(np.linalg.matrix_power(u, j) for j in range(13)), atol=1e-13)
