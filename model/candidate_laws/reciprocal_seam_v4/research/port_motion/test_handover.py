"""Audit the finite angular preparation and the independent recipient."""

import numpy as np
import pytest
from scipy.linalg import expm

from ..pair_guide import source
from . import handover as relay, handover_plan as forecast, ports, release, replay


@pytest.mark.parametrize("side", [0, 1])
def test_complete_echo_transfer(side):
    h = release.generator(side)[:24, :24]
    identity = np.eye(24)
    keep, fail = relay.contact(h)
    assert np.linalg.norm(keep.conj().T @ keep+fail.conj().T @ fail-identity) < 1e-12
    assert np.linalg.norm(keep+fail-identity*np.exp(-1j/12)) < 1e-12
    assert np.linalg.norm(keep-fail-expm(-2j*h)) < 1e-12
    assert np.linalg.norm(relay.send(identity)-identity*np.exp(-1j/12)) < 1e-12
    assert np.linalg.norm(relay.send(identity, echo=False)-expm(-2j*relay.WAIT)) < 1e-12
    # Compare every refusal and every amplitude with independent spectral propagation.
    e, u = np.linalg.eigh(h)
    s = np.cos(e-1/24)
    assert np.max(s[2:]**2) < .785 and np.min(s[:2]**2) > .985
    pair = source.Pair()
    for n in (0, 18, 162):
        z = release.launch(pair, n, side)[1]
        initial = u.conj().T @ np.kron(z, identity[:12, :1])
        x, book = relay.prepare(h, z)
        factors = np.exp(-1j*(e+1/24))*s
        wave = (factors**relay.ROUNDS)[:, None]*initial
        assert np.linalg.norm(u @ wave-x*np.sqrt(book["success"])) < 1e-12
        assert np.linalg.norm(wave[2:])**2/book["success"] < 5e-13
        refused = (s**2)**np.arange(relay.ROUNDS)[:, None] @ (
            (1-s**2)*np.linalg.norm(initial, axis=1)**2)
        assert np.linalg.norm(refused-np.asarray(book["failures"])[:, 0]) < 1e-12
        assert abs(book["initial"]+book["paid"]-book["retained"]
                   -sum(row[1] for row in book["failures"])) < 1e-12
        assert np.linalg.norm(x @ x.conj().T @ h-h @ x @ x.conj().T) < 1e-6


def test_finite_recipient_without_analytic_projection(monkeypatch):
    def forbidden(*args, **kwargs):
        raise AssertionError("The ideal selector entered the physical protocol")

    target = forecast.predict_delivery()
    monkeypatch.setattr(ports, "selection", forbidden)
    result = relay.run()
    for r, t in zip(result["rows"], target["rows"], strict=True):
        assert (r["side"], r["load"]) == (t["side"], t["load"])
        p = r["outcomes"][-1]/relay.TRIALS
        assert sum(r["outcomes"]) == relay.TRIALS
        assert replay.intersects(t["keep"], [p-relay.ERROR, p+relay.ERROR])
        assert t["keep"][0] <= r["filter"]["success"] <= t["keep"][1]
        assert replay.intersects(r["delay"]["price"], target["price"])
        assert r["meter"]["price"][0] < r["work"] < r["meter"]["price"][1]
        assert r["no_relay_echo"] > .166 and r["no_filter_echo"] > .160
        assert r["work"] < .158 and .118 < r["activation"] < .119
        assert replay.intersects(r["flight"]["far"], target["far"])
        q = 3*(2*r["side"]-1)
        assert r["flight"]["per_excess"][0] < q < r["flight"]["per_excess"][1]
        assert r["plus"] < target["tail"]
        assert r["exchange"]/relay.TRIALS < relay.ERROR
        assert sum(r["order"]) == relay.TRIALS
        plus, minus, _ = np.asarray(r["order"])/relay.TRIALS
        assert plus < target["dark"]+relay.ERROR
        assert replay.intersects([minus-relay.ERROR, minus+relay.ERROR], target["order"])
