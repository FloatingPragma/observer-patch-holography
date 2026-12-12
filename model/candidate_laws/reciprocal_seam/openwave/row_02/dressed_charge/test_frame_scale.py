"""Independent selector, physical exposure and counter checks."""

from itertools import product

import numpy as np
import pytest
from scipy.linalg import expm

from model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge import frame_scale as s


def matrices(k):
    """Basis path 0..8, exit 9 and storage 10, each with a five-valued selector."""
    path, _, store = s.op.arms.copies()[k]
    sites = path+(s.op.exits()[k], store[0])
    identity = np.eye(55)
    delta = np.repeat((*s.op.field(k), 0), 5)
    turn = np.diag(np.exp(-1j*delta/108))
    # A supplied real reflection prepares the five signs.
    u = np.eye(5)[0]-np.array([1., -1, 1, -1, 1])/np.sqrt(5)
    pulses = [np.kron(np.eye(11), np.eye(5)-2*np.outer(u, u)/(u@u))]
    schedules = [s.route(k, j)[1:28] for j in range(5)]
    for column in zip(*schedules, strict=True):
        perm = np.arange(55).reshape(11, 5)
        for j, edge in enumerate(column):
            if edge:
                a, b = map(sites.index, edge)
                perm[a, j], perm[b, j] = perm[b, j], perm[a, j]
        pulses.append(identity[:, perm.ravel()])
    # Nine modular readings and a round trip over eight links.
    for i in range(9):
        perm = np.arange(55).reshape(11, 5)
        if i % 2 == 0:
            perm[i] = np.roll(perm[i], i//2)
        pulses.append(identity[:, perm.ravel()])
        if i != 8:
            pulses.append(identity)
    pulses.extend([identity]*8)
    forward, inverse = identity, turn
    for op in pulses:
        forward = turn@op@forward
    for op in reversed(pulses):
        inverse = turn@op.T@inverse
    return forward[:, 50], inverse[50]


@pytest.mark.parametrize("k", (0, 1))
def test_receive_with_every_selector_value(k):
    out, back = matrices(k)
    expect = np.zeros((2, 11, 5), complex)
    expect[:, :10, 0] = s.pulses(k, "ordinary")
    np.testing.assert_allclose(np.array([out, back]).reshape(2, 11, 5), expect, atol=1e-12)
    assert s.loading(k) == ((-951, -951),)*5
    assert s.loading(k, True) == ((0, 0),)*5
    assert not np.isclose((out@back).imag, 0)
    assert abs(out@back) == pytest.approx(1)


def test_same_generator_both_paths():
    # Build the joint operator on the blank, one or two active arms and neutral trimer.
    # A common rest term on the complete fixed load acts on every block alike.
    neutral, even, odd = s.neutral_modes()
    np.testing.assert_allclose(neutral@even, 0, atol=1e-14)
    np.testing.assert_allclose(neutral@odd, odd/2)
    a, b = (s.contact("ordinary", k) for k in (0, 1))
    joint = np.kron(a, np.eye(10))+np.kron(np.eye(10), b)
    start, end = s.pulses(0, "ordinary")
    assert s.neutral_modes()[0].shape == (3, 3)
    for count, against in product((1, 2), (False, True)):
        h = a if count == 1 else joint
        launch = start if count == 1 else np.kron(start, start)
        read = end if count == 1 else np.kron(end, end)
        ref = odd if against else even
        for n in (0, 6):
            baseline = 4200/36+7
            t = n/3
            wave = expm(-1j*t*(neutral+baseline*np.eye(3)))
            idle = ref@wave@ref
            signal = (even@wave@even)*(read@expm(-1j*t*h)@launch)
            ideal = np.array([[abs(idle+z*signal)**2/4, abs(idle-z*signal)**2/4, 0, 0]
                              for z in (1, -1j)])
            np.testing.assert_allclose(s.records(count, against, np.array([n]))[0],
                                       ideal, atol=1e-12, rtol=0)


def test_counter_and_false_acceptance():
    result = s.run()
    assert result["tick"][0] < 1/3 < result["tick"][1]
    assert abs(result["neutral_transfer"]/s.SHOTS-np.sin(1/6)**2) < s.EPS
    for panel, expected in (("single", 1/4), ("pair", 1/2), ("one_against", -1/4),
                            ("two_against", 0)):
        lo, hi = result["estimates"][panel]
        assert lo < expected < hi and hi-lo < 5e-6
    assert result["predicted_pair"][0] < .5 < result["predicted_pair"][1]
    counts = np.asarray(result["counts"]["single"])
    assert s.recover(counts.astype(np.uint32)) == s.recover(counts)
    delayed = counts.copy()
    delayed[-1, :, :2] = counts[-1, :, 1::-1]
    with pytest.raises(ValueError, match="delays"):
        s.recover(delayed)
    with pytest.raises(ValueError, match="visibility"):
        s.recover(np.asarray(result["dephased_counts"]))
    counts[0, 0] += [-1, 0, 0, 1]
    with pytest.raises(ValueError, match="lost"):
        s.recover(counts)
    with pytest.raises(ValueError, match="complete"):
        s.recover(counts[1:])


def test_leakage_and_failure_denominators():
    for case in ("ordinary", "double", "contrast", "uniform", "upper"):
        prob = s.records(1, False, np.array([12]), case=case)[0]
        np.testing.assert_allclose(prob.sum(axis=1), 1)
        v, detector = s.pulses(0, case)
        out = expm(-4j*s.contact(case))@v
        assert np.isclose(prob[0, 2:].sum(), (1-abs(detector@out)**2)/2)
        if case == "ordinary":
            assert abs(out[9]) < 1e-13
            assert prob[0, 2:].sum() == 0
        else:
            assert prob[0, 2:].sum() > .09
            assert abs(out[9])**2 > 1e-4
