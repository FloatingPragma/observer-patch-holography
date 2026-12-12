"""Cross-check the catalogue balance without using its generator to infer motion."""
from math import comb, sin, sqrt

import numpy as np
import pytest
from scipy.linalg import expm

from model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge import guarded_scale as s


def test_catalogue_and_distinct_guard_outcomes():
    primary, spare = s.booking()
    assert primary == [1553752664, 1553752688, 1553752667, 1553752665, 1553752666, 1553752670]
    assert spare[:4] == [1360041109, 1360041142, 1360041111, 1360041108]
    assert [s.guarded(i) for i in [0, 4, 5, 6]] == [0, 0, 3, None]


@pytest.mark.parametrize("gain", (1., .5))
def test_paired_routes_and_one_vacancy(gain):
    h, x = s.route(False, gain)
    double, y = s.route(True, gain)
    links = np.diff(np.eye(3), axis=0)
    np.testing.assert_array_equal(h, gain*links.T@links/2+np.diag([0., .25, .5]))
    np.testing.assert_array_equal(h, double)
    np.testing.assert_array_equal(x+1, y)
    # A directly iterated two-arm filter, with all rejected flags.
    plus = (np.eye(3)+expm(-1j*h))/2
    minus = np.eye(3)-plus
    start, lost = np.eye(3)[:, 0], 0.
    for _ in range(s.FILTER):
        lost += np.linalg.norm(minus@start)**2
        start = plus@start
    v, keep, sine = s.filter_at_source(h)
    assert abs(keep+lost-1) < 1e-12 and sine < 1e-10
    np.testing.assert_allclose(start, v*sqrt(keep), atol=1e-13)
    for p in (0., .25, .75, 1.5):
        a, t = s.exposure("single", gain, p/2)
        b, u = s.exposure("shared", gain, p)
        joint, _ = s.exposure("disjoint", gain, p)
        np.testing.assert_allclose(a, b, atol=1e-13)
        np.testing.assert_allclose(joint.reshape(-1, 3, 3), a[:, :, None]*a[:, None, :],
                                   atol=1e-13)
        # Shared clock centre subtracts two units versus one on a single route.
        assert not np.allclose(t, u)


def test_clock_stencil_and_filter_error():
    x = np.linspace(0, 2, 10001)
    times = np.arange(1, s.DELAY+1)/3
    approx = np.sin(np.outer(x, times))@s.WEIGHTS
    bound = 2*(4*sin(1/3)**2)**s.DELAY/comb(2*s.DELAY, s.DELAY)
    assert np.max(abs(approx-x)) <= bound
    assert sqrt(3)*bound+4e-10*abs(s.WEIGHTS).sum() < 1e-8


def test_predictions_from_single_launch_without_joint_fits():
    data = s.run()["rows"]
    for single, distant, nearby in (data[:3], data[3:]):
        h, _ = s.route(False, single["gain"])
        ground = np.linalg.eigh(h)[1][:, 0]
        inertia = 1/(single["gain"]*(ground[:-1]@ground[1:]))
        assert single["shell"]["excluded"]
        for record, factor in [(single, 1), (distant, 2), (nearby, 4)]:
            lo, hi = record["inertia"]
            assert lo < factor*inertia < hi
            for reading in record["settings"]:
                for key in ["by_motion", "by_work"]:
                    a, b = reading[key]
                    assert a < factor*inertia < b
        assert nearby["inertia"][0] > 1.9*distant["inertia"][1]
    assert data[3]["inertia"][0] > 2*data[0]["inertia"][1]


def test_shell_test_accepts_actual_common_speed():
    for mass in (.3, 1., 5.):
        data = [dict(gain=k, speed=.7*sqrt(k*(k+2*mass))/(k+mass)) for k in (.1, .2, .5)]
        assert not s.shell_check(data, 1.)["excluded"]
    with pytest.raises(ValueError):
        s.shell_check(data[::-1], 1.)


def test_missing_or_changed_clocks_are_detected():
    rows = s.bank("single", 1., np.random.default_rng(42))
    with pytest.raises(ValueError, match="Incomplete"):
        s.infer("single", rows[:-1])
    rows[0]["positions"][0][0] -= 1
    with pytest.raises(ValueError, match="Malformed"):
        s.infer("single", rows)
    rows[0]["positions"][0][0] += 1
    rows[0]["phase"] = rows[-1]["phase"]
    with pytest.raises(ValueError):
        s.infer("single", rows)


def test_exchanging_the_two_endpoint_assignments():
    # Compute hopping independently on the antisymmetric two-particle space.
    ket = np.eye(4)
    wedge = np.column_stack([(np.kron(ket[a], ket[b])-np.kron(ket[b], ket[a]))/sqrt(2)
                             for a, b in s.OCCUPIED])
    hop = np.zeros((4, 4))
    hop[1, [0, 2, 3]] = hop[[0, 2, 3], 1] = -.5
    odd = wedge.T@(np.kron(hop, ket)+np.kron(ket, hop))@wedge
    h = s.junction(1., odd=True)
    np.testing.assert_allclose(h, odd+np.diag([1, 1.25, 1.5, 1.75, 1.5, 1.25]))
    # In the wedge representation the C,D reflection fixes AB and negates CD.
    reflect = ket[[0, 1, 3, 2]]
    r = wedge.T@np.kron(reflect, reflect)@wedge
    np.testing.assert_allclose(r@h, h@r, atol=1e-14)
    assert r[0, 0] > .99 and r[3, 3] < -.99
    # Check every moment needed by Cayley-Hamilton in integer arithmetic.
    for k in range(6):
        assert np.linalg.matrix_power((4*h).astype(int), k)[3, 0] == 0


def test_changed_opening_and_independent_joint_counter():
    table = s.junction_test()
    for row in table["trials"]:
        h = s.junction(row["gain"], row["opening"])
        p = abs(expm(-1j*row["ticks"]/3*h)[3, 0])**2
        assert abs(row["positive"]-p) < 1e-13
        assert abs(row["flags"]/table["shots"]-p) < table["radius"]
        if row["opening"]:
            assert row["odd"] > 1e-6 and row["tolerance"] is None
        else:
            assert row["odd"] < 1e-25
            if row["ticks"] == 12:
                assert row["tolerance"] > .05
    assert .5738 < table["trials"][1]["positive"] < .5739
    assert table["trials"][1]["tolerance"] > .189
