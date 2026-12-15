"""Direct checks of the occupied operator, both records and the exclusion controls."""

import numpy as np
import pytest

from ...dynamics import PHASE_DENOMINATOR, RATE
from ..electric_source import source as pump
from ..native_pairs.cable import target
from . import audit, balance, exchange, flight, orientation, plan, receiver, return_line, source


@pytest.fixture(scope="module")
def records():
    return balance.sample()


def test_restriction_over_the_entire_spectator_space():
    pair = source.Pair()
    assert pair.widths == [15, 20]
    assert pair.generator(0).shape == (625, 625)
    for n in plan.LOADS:
        status = audit.reduction(pair, n)
        assert status["columns"] == 180
        assert max(status[k] for k in ("isometry", "initial", "residual")) < 1e-10
        result = source.outcomes(pair, pair.launch(n))
        stock = pump.evolve(n, plan.COUNT, pump.LINKS, (0, 0), (1, 1))
        labels = [0]+[pump.words().index((5, *s)) for s in pump.ARMS]
        assert max(abs(result[:5]-abs(stock[labels])**2)) < 1e-10
        for changes in ({"sign": -1}, {"graded": False}):
            other = source.Pair(**changes)
            assert audit.reduction(other, n)["residual"] > 1
            alternate = source.outcomes(other, other.launch(n))
            assert max(abs(result-alternate)) > .1
    assert np.linalg.norm(pair.launch(18, blocked=True)[1]) == 0
    with pytest.raises(ValueError):
        source.create(*pair.arms[0], 0, 0)


def test_energy_conservation_and_charge_odd_tie(records):
    pair = source.Pair()
    g = source.connector()
    assert abs(g-RATE/np.sqrt(10)) < 1e-14
    for r in records["rows"]:
        n, fee = r["load"], r["even"]
        assert bool(r["matched"]) == (fee == 0)
        x, y = pair.launch(n, even=fee)
        p = np.linalg.norm(y)**2
        sign = 2*balance.signs(pair, (x, y))-1
        w = [balance.pulses(modes, v/np.sqrt(p)) @ [2*RATE, 9/PHASE_DENOMINATOR]
             for modes, v in zip(pair.modes, (y, y.T), strict=True)]
        assert abs(p*(sum(w)+2*fee-n/PHASE_DENOMINATOR)+g*sign) < 1e-10
        assert abs(pair.generator(n)-pair.generator(n, odd=.37)).max() == 0
        assert abs(sign) > .05
        assert r["fee"][0] < 2*fee < r["fee"][1]
        assert (r["fee"][0] > 0) == bool(fee)
        assert sum(r["counts"]) == plan.TRIALS
    with pytest.raises(ValueError):
        balance.ratio((1, 2), (-.1, .1))


def test_stored_delay_and_mixing(records):
    low, high = np.linalg.eigvalsh(target(5, 0))
    assert high > np.pi/2
    for r in records["rows"]:
        for arm in r["arms"]:
            assert arm["rest"][0] < low < arm["rest"][1]
            assert arm["work"][0] > low
            a, b = arm["flight"]["upper"]
            assert 0 < a < b < 1
            if r["load"] == 162:
                assert a > .49
    with pytest.raises(ValueError):
        plan.flight((1, 2), (1, 2), records["calibration"])


def test_signed_replica_and_rotation_bill(records):
    data = receiver.sample(records)
    d = 9/PHASE_DENOMINATOR
    for k in data["sensors"]:
        assert k["price"][0] < d < k["price"][1]
    assert data["opposite"]["price"][0] < -d < data["opposite"]["price"][1]
    for r in data["rows"]:
        assert r["fee"][0] <= 2*r["even"] <= r["fee"][1]
        assert (r["fee"][0] > 0) == bool(r["even"])
    for r in audit.sample(records)["rows"]:
        x, y = r["banks"]
        assert abs(x["direct"]-y["direct"]) < 1e-10
        for b in (x, y):
            a, c = b["estimate"]
            assert .05 < a < b["direct"] < c


def test_no_filter_on_delivery(records):
    rows = flight.sample(records)["rows"]
    assert len(rows) == 24
    for r in rows:
        charge = 3 if r["side"] else -3
        assert r["per_lower"][0] < charge < r["per_lower"][1]
        assert r["passed"]
        if r["tick"] == 308:
            assert r["far"][1] < r["predicted"]["low_only"]-.002
            if r["load"] == 162:
                assert r["far"][1] < .54
    pair = source.Pair()
    x = audit.spectators(pair.arms[0][0])
    for k, device in enumerate(pair.arms[0]):
        v = source.rotate(device)
        assert np.linalg.norm(v.T@v-np.eye(len(v))) < 1e-12
        if k:
            for col in (0, 1):
                injected = pair.modes[0][col] @ x
                wrong = device.book.occupied[:, col] != 1
                assert np.linalg.norm((v @ injected)[wrong]) < 1e-12
        else:
            wrong = device.book.occupied[:, :2].sum(axis=1) > 0
            assert np.linalg.norm((v @ x)[wrong]) < 1e-12


def test_exchange_uses_two_whole_outputs():
    targets = orientation.forecast()
    results = exchange.sample(targets)
    assert results["count"] == 720
    for t, r in zip(targets["rows"], results["rows"], strict=True):
        assert r["passed"] == 120
        assert abs(r["turn"]-r["aligned"]) <= 2*results["error"]
        assert r["unsigned"] > .75
        assert r["aligned"] > results["error"]
        lo, hi = t["purity"]
        assert (1-hi)/2-results["error"] <= r["aligned"] <= (1-lo)/2+results["error"]
        if t["load"] == 162:
            assert .23 < r["aligned"] < .24
        else:
            assert r["aligned"] < .003


def test_source_reversal_and_ambiguity(records):
    results = return_line.sample(records)
    m = np.linalg.eigvalsh(target(5, 0))[0]
    d = 1/PHASE_DENOMINATOR
    for r in results["rows"]:
        case = r["case"]
        shifts = d if case == "active" else 0
        joint = d if case == "joint" else 0
        expected = dict(parked=2*d if case == "even" else 0, left=m+shifts, right=m-shifts,
                        both=2*m+joint, interaction=joint)
        for key, (a, b) in r["readings"].items():
            assert a < expected[key] < b and b-a < 2e-8
        rejected = {key for key, passed in r["passed"].items() if not passed}
        assert rejected == {"active": {"left", "right"},
                            "joint": {"both", "interaction"}}.get(case, set())
        for block in r["blocks"]:
            assert np.all(np.sum(block["counts"], axis=-1) == results["trials"])
    for row in return_line.controls():
        assert row["copied"] == row["odd"] == 0
        assert row["phase"] < 1e-10


def test_direct_return_from_the_five_source_amplitudes():
    from scipy.stats import binom

    pair = source.Pair()
    trial = return_line.prepare(pair, "ordinary")
    raw = pump.evolve(0, plan.COUNT, pump.LINKS, (0, 0), (1, 1))
    y = np.array([raw[pump.words().index((5, *s))] for s in pump.ARMS]).reshape(2, 2)
    e, v = np.linalg.eigh(target(5, 0))
    t = np.arange(return_line.plan.DELAYS+1)
    home = (np.exp(-1j*np.outer(t, e))*v[0]) @ v.T
    equal = np.einsum("ni,ij,nj->n", home, y, home)
    weights = binom.pmf(t, t[-1], .5)
    for s, p in zip((1, 1j), return_line.rates(pair, "ordinary", (1, 1), trial)[0], strict=True):
        for sign, value in zip((s, -s), p[:2], strict=True):
            assert abs(value-weights @ (abs(raw[0]+sign*equal)**2/2)) < 1e-10
