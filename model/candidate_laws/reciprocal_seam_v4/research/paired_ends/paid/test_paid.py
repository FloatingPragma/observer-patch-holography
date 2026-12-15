"""Direct checks of preparation, energy balance, two-rail interference and control laws."""

import numpy as np
import pytest
from scipy.linalg import block_diag, expm

from .. import audit, guide
from . import detector as d, occupations, read, source
from .__main__ import replay


@pytest.mark.parametrize("n,spins", [(1, 2), (2, 1)])
def test_site_basis_sources(n, spins):
    for k in (1, 2):
        hit, stay = [], []
        for filled in (False, True):
            out = occupations.site_check(n, spins=spins, counts=k, filled=filled)
            assert out["commutator"] < 1e-12
            assert abs(out["total"]-1) < 1e-12
            assert abs(out["switch"])+abs(out["free_change"]) < 1e-12
            hit.append(out["hit"])
            stay.append(out["unchanged"])
        h = k*guide.RATE
        np.testing.assert_allclose(hit, [(np.sin(3*h)/3)**2, np.sin(h)**2], atol=1e-12)
        np.testing.assert_allclose(stay, [(1+(np.cos(3*h)-1)/9)**2, np.cos(h)**2], atol=1e-12)
    for step in (0., guide.FIELD):
        out = occupations.site_check(n, spins=spins, offset=.13, detuning=step)
        expected = source.matched(detuning=step)
        assert abs(out["hit"]-expected["hit"]) < 1e-12
        assert abs(out["switch"]-expected["switch"]) < 1e-12
        assert abs(out["free_change"]-expected["switch"]) < 1e-12


def port(n, side):
    # Fix the common sign of the mirrored low pair. Choose the spin last.
    t = np.eye(n)-2*np.eye(n, k=-1)
    left = np.linalg.svd(t)[0][:, -1]
    return np.kron(np.r_[left, side*left[::-1]]/np.sqrt(2), np.eye(2))


@pytest.mark.parametrize("n", [8, 16])
@pytest.mark.parametrize("side", [1, -1])
def test_full_occupied_propagation(n, side):
    time = 2**n
    rest = guide.matrix(n)
    v = np.linalg.eigh(rest)[1][:, :2*n]
    sea = v @ v.conj().T
    incoming = port(n, side)[0]
    opposite = port(n, -side)
    ident = np.eye(4*n)
    split = np.kron(np.array([[1, 1], [1, -1]]), ident)/np.sqrt(2)
    detector = np.r_[incoming, 0*incoming]
    data = d.probabilities(n, side)
    for ticks in (1, 2, 3):
        axes = 3 if ticks == 3 else 1
        k = np.array([axes == 3, axes == 3, True])/time
        pushed = guide.matrix(n, k)
        u = expm((-1j*ticks*time)*pushed)
        parked = expm((-1j*ticks*time)*rest)
        joint = block_diag(parked, u) @ split
        work = source.push_work(n, ticks, axes)
        for flag in (0, 1):
            prepared = sea+flag*side*np.outer(incoming, incoming)
            after = u @ prepared @ u.conj().T
            actual = np.trace(rest @ (after-prepared)).real
            assert abs(actual-work["loaded" if flag else "blank"]) < 1e-9
            if ticks == 3:
                down = opposite[1]
                for i, target in enumerate([down, (opposite[0]+down)/np.sqrt(2),
                                             (opposite[0]+1j*down)/np.sqrt(2)]):
                    assert abs(np.vdot(target, after @ target)-data["spin"][flag, i]) < read.PAD
                continue
            assert abs(incoming @ after @ incoming-data["direct"][ticks-1, flag]) < read.PAD
            both = joint @ block_diag(prepared, sea) @ joint.conj().T
            for i, phase in enumerate(d.PHASES):
                collect = split @ block_diag(ident, phase*ident)
                v = collect.conj().T @ detector
                actual = np.vdot(v, both @ v)
                assert abs(actual-data["arms"][ticks-1, flag, i]) < read.PAD


def test_preparations_and_work():
    for n in guide.DEPTHS:
        bill = source.balance(n)
        assert abs(bill["hit"]+bill["unchanged"]+bill["other"]-1) < 1e-13
        assert bill["paid_failure"] > 0 and bill["paid_success"] > 0
        assert abs(bill["debit_failure"]-bill["paid_failure"]) < 1e-13
        hit, prices, misses = source.outcomes(n)
        assert np.isclose(hit, .5/(2*n+1)**2)
        assert np.isclose(prices[0]*2**n, np.arcsin(2*source.neutral_rate(n)-1))
        assert np.all(prices[1:] < 0)
        assert misses.shape == (2*n+1, 2*n+1)
        assert 9*guide.RATE/(16*2.**(3*n)) < read.PAD
    assert bill["paid_failure"]/bill["paid_success"] > 1e60


def test_blind_counts_and_controls():
    summary, raw = replay()
    assert len(summary["measurements"]) == 24
    for row in summary["measurements"]:
        result = row["ordinary"]
        n, side = result["n"], result["side"]
        assert result["consistent"] and all(result["passed"])
        assert result["charge"][0] < -3*side < result["charge"][1]
        assert result["charge"][1]-result["charge"][0] < .012
        for limit in audit.isolate(n, steps=32):
            truth = np.sqrt(float(limit))*guide.RATE/4
            for key in ("phase", "kinetic", "debit"):
                assert result[key][0] <= truth <= result[key][1]
        assert not row["slower"]["consistent"] and not any(row["slower"]["passed"])
        assert row["reflected"]["consistent"]
        assert row["reflected"]["passed"] == [True, True, False]
        assert row["copied"] == "No resolved interference"
    assert sum(x.size for row in raw for x in row.values() if isinstance(x, np.ndarray)) < read.BUDGET
    for row in raw:
        assert row["outcomes"].sum() == d.TRIALS
        if row["filled"]:
            assert row["outcomes"][0] == d.TRIALS
        else:
            assert min(row["outcomes"]) > 0


def test_incomplete_measurement():
    for invalid in ([True, False], [3, 5], [4, -1], [1., 1.], [d.TRIALS+1, 1]):
        with pytest.raises(ValueError):
            read.frequency(invalid)
    with pytest.raises(read.Unresolved):
        read.frequency([0, 0])
    with pytest.raises(read.Unresolved):
        read.clock(np.tile([d.TRIALS, d.TRIALS//2], (2, 2, 4, 1)), 1)
