"""Audit the charging, spatial and sign comparisons on the same occupied modes."""

import numpy as np
import pytest
from scipy.linalg import expm

from ... import charts
from . import clock, exact, frames, pulse, spin
from .release import EYE, Ring, wave


def test_exact_chart():
    assert exact.verify() == dict(rank=2, orthogonal_axes=3, conjugations=36)


def test_twelve_directions_and_the_wrong_doublet():
    c = frames.census()
    assert c["lifts"] == 120 and c["frames"] == 5
    assert 0.139 < c["accepted"] < 0.14
    assert max(*c["errors"], c["opposite"]) < 1e-13
    axes = frames.calibration()
    assert np.linalg.det(axes) == pytest.approx(1)
    directions = np.array([frames.axis(charts.vertex(i)[:3, :3]) for i in range(12)])
    # All calibrated spin analysers on all decoded maps, using actual probabilities.
    v, _ = frames.code()
    sigma = (directions @ axes @ frames.PAULI.reshape(3, 4)).reshape(12, 2, 2)
    plus = np.linalg.eigh(sigma)[1][:, :, 1].T
    inputs = v @ plus
    for p, _, u in charts.lifts():
        outputs = frames.turn(p, u) @ inputs
        measured = abs(inputs.conj().T @ outputs)**2
        expected = (1 + directions @ directions[list(p)].T)/2
        np.testing.assert_allclose(measured, expected, atol=1e-13, rtol=0)
    # A bare weak turn leaks charge and has a different rotation character.
    direct = charts.vertex(0)
    assert abs(direct[3, 4])**2 > .1
    assert abs(np.trace(frames.bloch(direct[3:, 3:]))-np.trace(direct[:3, :3])) > 2
    assert np.linalg.norm(frames.selector() @ np.kron(np.ones(5), [1., 0.])) < 1e-14


def test_frame_price_is_necessary_for_the_lowest_pair():
    v, _ = frames.code()
    h = spin.energy()
    eig = np.linalg.eigvalsh(h)
    assert np.linalg.norm(h @ v-eig[0]*v) < 1e-14
    assert eig[2]-eig[0] > np.ptp(np.linalg.eigvalsh(Ring().h))
    wrong = spin.energy(-1)
    assert np.min(np.linalg.eigvalsh(v.conj().T @ wrong @ v)) > np.linalg.eigvalsh(wrong)[7]
    uniform = np.kron(np.ones((5, 1))/np.sqrt(5), np.eye(2))
    assert np.linalg.norm(wrong @ uniform-np.linalg.eigvalsh(wrong)[0]*uniform) < 1e-13


@pytest.mark.parametrize("parity", (0, 1))
def test_fourteen_charge_comparison(parity):
    s = Ring(parity)
    cell = spin.Cell(s, parity)
    levels = np.linalg.eigvalsh(cell.h[:120, :120])
    assert abs(levels[12]-levels[11]-2/324) < 1e-13
    for store in (12, 13):
        data = cell.scale(store)
        np.testing.assert_allclose(data["relative"], [1/324]*2, rtol=0, atol=5e-14)
        for k, v in cell.preparations(store).items():
            record = data["banks"][k]
            assert record["width"] < 1e-11
            assert np.linalg.norm(v.conj().T @ v-np.eye(14)) < 1e-13
            assert abs(sum(record["prices"])-np.trace(v.conj().T @ cell.h @ v)) < 1e-13
            assert record["rim"] == pytest.approx(dict(ref=12, extra=13, hole=11)[k])
            assert abs(record["rim"]+sum(record["parked"])-14) < 1e-13

    turn = spin.compare_orders()
    assert cell.compare(turn) == pytest.approx(dict(ref=1., extra=-1., hole=-1.))
    for pair in spin.half_turns():
        assert len(pair) == 2
        for half in pair:
            assert cell.compare(half @ half) == pytest.approx(dict(ref=1., extra=-1., hole=-1.))
    # The two signed words with the same decoded vertex map have different fifth powers.
    fifth = np.linalg.matrix_power(frames.vertex(0), 5)
    assert cell.compare(fifth) == pytest.approx(dict(ref=1., extra=1., hole=1.))
    words = [frames.turn(p, u) for p, _, u in charts.lifts()
             if np.linalg.norm(u[:3, :3]-charts.vertex(0)[:3, :3]) < 1e-12]
    actual = [cell.compare(np.linalg.matrix_power(w, 5))["extra"] for w in words]
    assert sorted(actual) == pytest.approx([-1., 1.])
    assert cell.exchange() == pytest.approx(dict(aligned=-1., opposite=0.), abs=1e-13)


def test_interfere_and_move_in_the_full_code():
    s = Ring()
    cell = spin.Cell(s, 1)
    t = 7
    u = expm(-1j*t*cell.h)
    # The common frame price cancels at the stationary and parked ports.
    rest = spin.lift(wave(1), cell.a)
    park = spin.lift(EYE[12], cell.a)
    np.testing.assert_allclose(clock.interfere(u @ u, rest, park),
                               clock.banks(s, 1, 12, t)[0], rtol=0, atol=1e-13)
    for hole in (True, False):
        site = 0 if hole else 1
        data = cell.preparations()

        def move(v):
            start = v.copy()
            start[10*site:10*site+10] *= -1
            return cell.measure(u @ start)[1]

        ref = move(data["ref"])
        moved = move(data["hole" if hole else "extra"])
        observed = (ref-moved) if hole else (moved-ref)
        prediction = pulse.forecast(s.motion(), t)
        assert abs(observed[site]-prediction["home"]) < prediction["radius"]
        assert abs(sum(observed[1-site:12:2])-prediction["opposite"]) < prediction["radius"]


def test_scalar_and_twisted_half_turns():
    s = Ring()
    for sign in (-1, 1):
        t, r = spin.twist(sign)
        a = np.linalg.matrix_power(t, 6)
        np.testing.assert_array_equal(a @ r, sign*r @ a)
        h = s.idle[:12, :12]+s.gain*(2*np.eye(12)-t-t.T)
        assert np.linalg.norm(r @ h - h @ r) < 1e-14
        assert np.linalg.norm(a @ h - h @ a) < 1e-14
        level = np.linalg.eigvalsh(h)
        gap = level[6]-level[5]
        if sign == -1:
            assert gap > .81
        else:
            assert gap == pytest.approx(2/324)
