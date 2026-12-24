"""Audit the measured sign and electric impulse without a latent field trajectory."""
from math import pi

import numpy as np
import pytest

from ..unison_loom import balance, reader
from . import sign_impulse as si, test_coast
from .test_partner import routes


def test_results():
    data = si.report()
    a = data["panels"]
    assert [a[k]["signs"] for k in ("all", "charged", "first")] == [8177, 3045, 714]
    assert abs(a["all"]["z"]+.535467) < 1.e-5
    assert a["all"]["unit"] < .674 and a["unit_gain"]["unit"] < .818
    assert a["all"]["largest"] < 2.362
    assert data["all_exchanges"] == 6307
    assert 54.54 < sum(data["full_ceiling"]) < 54.55
    assert .000287 < data["fast"] < .000288
    assert 12*10**6*data["fast"]**2 < 1
    assert all(r["information"] <= r["ceiling"] for r in data["runs"].values())


@pytest.mark.parametrize("key", si.cf.bookings())
def test_routes_and_scores(key, monkeypatch):
    a = si.prepare(key)
    info, tape, signs = si.cf.delivery(key)
    frame = si.surface.frame(info)
    _, trail = routes(info, frame)
    flux = balance.observations(info, tape, signs)[2]
    selected = (np.linalg.norm(trail, axis=2) > 1.e-10)[:si.clock.STOP]
    # Some closed excursions could cancel. Include every measured swap.
    rows = si.cf.traces(info, signs)[0]
    rows = rows[(rows["write"] <= si.clock.STOP) & (rows["hops"] > 0)]
    index = (rows["write"]-1, rows["end"])
    selected[index] = True
    assert selected.sum() == len(rows) and np.all(signs[:len(selected)][selected])
    assert np.array_equal(signs[index] > 0, a["signs"])
    # The current component cancels even with varying per-write gain.
    alt = dict(a, impulse=a["impulse"]+np.arange(len(signs))[:, None]*a["current"])
    for base, changed in zip(si.panel(a, slice(None))["bands"],
                             si.panel(alt, slice(None))["bands"], strict=True):
        assert abs(base["score"]-changed["score"]) < 1.e-10
    # Make the two detector amplitudes separately with a direct propagation.
    if key in ("L2-6093", "L1-8092"):
        durations = np.broadcast_to([1., 0., 0., 0.], (1, *selected.shape, 4))
        reset = reader.RESET.copy()
        p = test_coast.direct(info, tape, signs, durations)[0, :, :, 0]
        np.testing.assert_allclose(p[index], a["p"], rtol=0., atol=1.e-7)
        z = []
        for mask in ([1, 1, 1, 0, 0], [0, 0, 0, 1, 1]):
            monkeypatch.setattr(reader, "RESET", reset*mask)
            z.append(test_coast.direct(info, tape, signs, durations)[0, :, :, 0][index])
        np.testing.assert_allclose(z[0]-z[1], a["g"], rtol=0., atol=1.e-7)
    comp = si.panel(a, slice(None))
    for j, band in enumerate(si.thermal.BANDS):
        p = frame["P"][:, band]
        v = frame["V"][:, band]
        k = frame["k"][band][0]
        variance = 6+13/75*k*k*(v[:, 0]@v[:, 0])
        score = 0.
        for t in np.unique(a["write"]):
            keep = a["write"] == t
            weights = a["g"][keep]/np.where(a["signs"][keep], a["p"][keep], a["p"][keep]-1)
            w = weights @ trail[t, rows["end"][keep], band]
            current = flux[t] @ p
            if np.linalg.norm(current) > 1.e-10:
                basis = np.linalg.qr(current[:, None], mode="complete")[0][:, 1:]
                w = basis @ (basis.T @ w)
            assert abs(w @ current) < 1.e-10
            electric = tape["close"][t]-(tape["lo"][t]+tape["hi"][t])/2
            loops = (2*tape["rate"][t, :, 1]-3*tape["rate"][t, :, 3])*frame["sgn"]/5
            score += (electric @ p @ w+k/3*(loops @ v @ w))/variance
        assert abs(score-comp["bands"][j]["score"]) < 1.e-8
        assert abs(np.sum(trail[:, :, band]**2)/variance-a["total"][j]) < 1.e-8


def test_meter_conjugate():
    # Keep the opening pointer and the signed shift on its conjugate
    # explicitly. Numerically differentiate the post-selected wavefunction.
    a, b = .27+.04j, -.15j
    t = .19
    x, w = np.polynomial.hermite.hermgauss(48)
    for action in (0., .013, 1/6):
        for centre in (-2.4, 1.1, 3.2):
            def wave(r):
                phase = (5/12)*t*(centre+6*action*r)
                return (a*np.exp(1j*phase)+b*np.exp(-1j*phase))*np.exp(-r*r/2)
            step = 1.e-5
            deriv = (wave(x+step)-wave(x-step))/(2*step)
            value = (w @ (-1j*wave(x).conj()*deriv*np.exp(x*x)))/np.sqrt(pi)
            assert abs(value-6*action*(5/12)*t*(abs(a)**2-abs(b)**2)) < 1.e-10


def test_detector_control():
    # Any projector obeys the bound. Measuring the block itself reaches it.
    rng = np.random.default_rng(42)
    for _ in range(25):
        hand = rng.normal(size=5)+1j*rng.normal(size=5)
        for block in (hand[:3], hand[3:]):
            block /= np.sqrt(2)*np.linalg.norm(block)
        unitary = np.linalg.qr(rng.normal(size=(5, 5))+1j*rng.normal(size=(5, 5)))[0]
        meter = unitary[:, :2].conj().T
        a, b = meter[:, :3]@hand[:3], meter[:, 3:]@hand[3:]
        p = np.linalg.norm(a+b)**2
        g = np.linalg.norm(a)**2-np.linalg.norm(b)**2
        assert g*g <= p*(1-p)+1.e-12
        z = np.linalg.norm(hand[:3])**2
        assert abs(z*z-z*(1-z)) < 1.e-12
