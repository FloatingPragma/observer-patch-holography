"""Cross-check the reduced experiment against the complete stock and field records."""

from math import hypot, pi, sin

import numpy as np
import pytest
from scipy.linalg import expm

from ...dynamics import RATE
from ..native_pairs import cable, visit
from ..work import rule
from . import balance, lane, predict, return_clock, validation, wires, words


@pytest.mark.parametrize("f", predict.FIELDS)
def test_paid_local_paths(f):
    assert not rule.repair(6, 0, 0, 8)[0].admitted
    strict = lane.strict()
    assert strict["accepted"] == .5 and sum(r["chance"] for r in strict["records"]) == 1
    assert {r["flux"] for r in strict["records"] if r["right"] == 5} == {3}
    for size, offers, expected in ((2, 1, 70), (3, 1, 1638), (4, 1, 32604), (2, 2, 98)):
        records = wires.audit(size, f, offers)
        assert records["pairs"] == expected and records["patterns"] == 15
        assert records["max_writes"] == 4 and min(records["disabled"]) > 0
        for added in range(offers+1):
            b = words.Book(size, added, offers)
            h = b.generator(f)
            assert not (h-h.T).nnz
            assert np.count_nonzero(h.diagonal())+2*sum(
                sum(b.occupied[:, i] > b.occupied[:, j])
                for i in range(2*b.contacts)
                for j in (i+1, i+2) if j < 2*b.contacts and (i % 2 == 0 or j-i == 2)
            ) == h.count_nonzero()
    with pytest.raises(ValueError, match="headroom"):
        words.replay(2, f, (0,), 16, short=0)


@pytest.mark.parametrize("f", predict.FIELDS)
def test_spectrum_and_raw_occupation(f):
    m = np.linalg.eigvalsh(cable.target(5, f))
    for n in (2, 3, 4):
        h = lane.operator(n, f)
        expected = list(m)
        basis = lane.bands(n)
        assert np.linalg.norm(basis.T @ basis-np.eye(n)) < 1e-12
        diff = np.diff(basis, axis=0)
        waves = [2*sin(pi*j/(2*n)) for j in range(n)]
        assert np.linalg.norm(diff.T @ diff-np.diag(np.square(waves))) < 1e-12
        for k in waves[1:]:
            for value in m:
                e = hypot(value, k*RATE)
                expected.extend([e, -e])
        assert max(abs(np.sort(expected)-np.linalg.eigvalsh(h))) < 1e-12
        assert np.linalg.norm(lane.contact(f, True)+cable.Z @ cable.target(5, f) @ cable.Z) < 1e-12
    # Compare both conditional switch prices on complete words.
    h, p, y, ledger = lane.offer(2, f)
    stops = (0, 1, 4, 17)
    bill, observations = words.replay(2, f, stops, lane.STEPS)
    for k in ("work", "weighted_refusal"):
        assert abs(bill[k]-ledger[k]) < 1e-9
    for row in observations:
        u = expm(-1j*row["count"]*h)
        z = np.diag(u @ p @ u.conj().T)+abs(u @ y)**2
        assert max(abs(ledger["total"]*z-row["hit"])) < 1e-9
    assert bill["work"] > 1 and bill["weighted_refusal"] > .2
    assert ledger["total"] == pytest.approx(bill["admitted"])


def test_frozen_click_forecast():
    data = predict.sample()
    assert data["rates"] == 156
    for r in data["rows"]:
        m = np.linalg.eigvalsh(cable.target(5, r["field"]))[0]
        assert r["m"][0] < m < r["m"][1]
        assert r["gain"][0] < RATE < r["gain"][1]
    result = validation.validate(predict.forecast(data))
    for r in result["rows"]:
        assert r["passed"] == 70 and r["observed"] < result["error"]
        assert r["residual"] < 1e-7
        assert r["ledger"]["reference"]["deviation"] < 1e-7
        controls = r["controls"]
        assert controls["short=1"] == 0
        assert min(v for k, v in controls.items() if k != "short=1") > .09
    with pytest.raises(ValueError):
        predict.infer((.1, .2), (.1, .2))
    with pytest.raises(ValueError, match="Ramp"):
        words.replay(2, -1, (0,), 256)


def test_switch_cost_and_phase():
    for row in balance.sample()["rows"]:
        p = row["preparation"]
        assert .25 < p["admitted"] < .26
        a, b = row["work"]
        assert 0 < a < p["energy"] < b and b-a < .005
        assert p["spread"] < 1e-9
    for f in predict.FIELDS:
        same, _ = balance.release(f, 1)
        reverse, _ = balance.release(f, 1, sense=-1)
        assert abs(same[1, 3, 0]-same[0, 3, 0]) < 1e-10
        assert reverse[1, 3, 0]-reverse[0, 3, 0] > .3
        (base, x), (live, y) = balance.inputs(f, 1)[0]
        assert np.linalg.norm(y[live.labels[[13, 14]]]-y[live.labels[[28, 44]]]) < 1e-12
        assert base.words[x.argmax()] == 12


@pytest.mark.parametrize("delta", [0., 1/16])
def test_local_source_clock(delta):
    for row in return_clock.sample(delta=delta)["rows"]:
        f, n = row["field"], row["size"]
        m = visit.prepare(f)[1]["energy"]
        a, b = row["price"]
        assert a < m+delta < b
        h = lane.operator(n, f)+delta*np.eye(4*n-2)
        e, v = np.linalg.eigh(h)
        # Compare the signed return with a separate one-body propagation.
        t = np.array(return_clock.OFFSETS)+return_clock.DELAYS/2
        z = np.exp(1j*np.outer(t, e)) @ (v[0]**2*np.cos(e/2)**return_clock.DELAYS)
        p = return_clock.rates(n, f, delta=delta)
        assert max(abs(p[:, 0]-p[:, 1]+1j*(p[:, 2]-p[:, 3])-z)) < 1e-7
        assert min(abs(np.delete(e, np.argmin(abs(e))))) > .72
    if not delta:
        for f in predict.FIELDS:
            r = return_clock.controls(f)
            assert r["copy"] < 1e-10 and r["inversion"] < 1e-10
            assert r["short"] > .2 and r["difference"] > .2
        with pytest.raises(ValueError, match="return"):
            return_clock.sample(copied=True)
