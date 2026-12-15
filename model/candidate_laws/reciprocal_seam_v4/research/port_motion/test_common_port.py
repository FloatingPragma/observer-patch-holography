"""Test all 24 directions, unrestricted references, matched endpoints and controls."""

import numpy as np
import pytest

from . import common_port as relay, handover, ports, release, replay


@pytest.mark.parametrize("charge", [-3, 3])
def test_arbitrary_input_and_reference(charge):
    a = ports.links(charge)
    rng = np.random.default_rng(1301)
    side = int(charge > 0)
    h = release.generator(side, links=a)
    for _ in range(3):
        phases = np.exp(2j*np.pi*rng.random(12))
        b = ports.links(charge, phases)
        t, r = relay.transfer(a, b)
        eye = np.eye(24)
        assert np.linalg.norm(t.conj().T @ t+sum(x.conj().T @ x for x in r)-eye) < 1e-12
        for operator in (t, *r):
            scalar = np.linalg.norm(operator[:, 0])**2
            assert np.linalg.norm(operator.conj().T @ operator-scalar*eye) < 1e-12
            assert np.linalg.norm(operator.conj().T @ handover.WAIT @ operator
                                  -scalar*handover.WAIT) < 1e-12
        expected = np.tile((phases/phases[0])**charge, 2)
        assert np.linalg.norm(t-t[0, 0]*np.diag(expected)) < 1e-12
        # The same action repeated on the three guide contacts preserves the full release.
        lift = np.kron(np.eye(3), t)
        dest = release.generator(side, links=b)
        assert np.linalg.norm(dest @ lift-lift @ h) < 1e-12
        # A reference entangled with the port survives only with coherent erasure.
        v = (t[:12, :12]/t[0, 0]).ravel()/np.sqrt(12)
        mask = np.equal.outer(np.repeat(np.arange(12), 12), np.repeat(np.arange(12), 12))
        rho = np.outer(v, v.conj())
        assert np.vdot(v, rho @ v).real == pytest.approx(1)
        assert np.vdot(v, (mask*rho) @ v).real == pytest.approx(1/12)


def test_two_independent_phasings(monkeypatch):
    def forbidden(*args, **kwargs):
        raise AssertionError("Using the ideal selector")

    monkeypatch.setattr(ports, "selection", forbidden)
    data = relay.run()
    eps = data["error"]
    for row in data["rows"]:
        observed = row["counts"][-1]/data["trials"]
        assert replay.intersects(data["expected"], (observed-eps, observed+eps))
        trial = row["ordinary"]
        assert .983 < trial["rate"] < .984
        assert trial["mismatch"] < 1e-12
        assert min(trial["direct"], trial["copied"]) > .70
        assert row["reversed"]["mismatch"] > 2
        assert row["reversed"]["received"] > .49
        for name in ("meter", "delay"):
            lo, hi = row[name]["price"]
            assert lo < trial["received"] < hi
        plus, minus, _ = row["order"]
        assert plus/data["trials"] < eps
        assert abs(minus/data["trials"]-.000391) <= eps
