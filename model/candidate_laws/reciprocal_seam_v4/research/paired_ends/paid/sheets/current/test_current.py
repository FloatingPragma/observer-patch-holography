"""Check the filled sheet, the reduced two-spin law and blind prediction."""

from copy import deepcopy
import json

import numpy as np
import pytest
from scipy.linalg import block_diag

from .... import guide
from ... import spatial
from ...read import Unresolved, intersects
from .. import Q, T, bench
from . import ATTEMPTS, SEATS, read, source
from .__main__ import run


@pytest.fixture(scope="module")
def result():
    return json.loads(json.dumps(run(raw=True), allow_nan=False))


@pytest.mark.parametrize("side", (1, -1))
@pytest.mark.parametrize("axis", (0, 1))
@pytest.mark.parametrize("change", ("common", "flip", "slip"))
def test_scalar_reduction(side, axis, change):
    a = bench.Array()
    passed, measured = source.signals(a, side, axis, change)
    word = (1-axis, axis, 0)
    p, w, e, m, y = bench.bands(a, word, change)
    i = np.argmin(e[0])
    assert m[0, i] > 0
    assert np.count_nonzero(e+side*a.fee < 1) == 1
    expected = w[0, i]*(1+m[0, i]/e[0, i])/2
    taps = np.array([m[0, i], y[0, axis], y[0, 2]])/(e[0, i]*SEATS*a.period)
    np.testing.assert_allclose(passed, expected, rtol=0, atol=1e-14)
    np.testing.assert_allclose(measured, [taps, taps*np.sin(2*side*p[0]*a.separation)],
                               rtol=0, atol=2e-15)


@pytest.mark.parametrize("side,axis", ((1, 0), (-1, 1)))
def test_measure_all_seats_against_the_filled_background(side, axis):
    a = bench.Array()
    # Resolve each travelling component and every filled line on the sheet.
    spin = np.array([1., 1j**axis])/np.sqrt(2)
    raw = np.kron(np.r_[np.eye(8)[0], side*np.eye(8)[-1]], spin)
    filled, waves = [], []
    direction = np.eye(3)[axis]
    transverse = np.cross([0, 0, 1], direction)
    for sign in (-1, 1):
        p = sign*Q*a.shift[axis]/a.period
        k = sign*Q*direction+[0, 0, p]
        blocks = [spatial.spatial(8, k+[0, 0, 2*np.pi*t/a.period], spatial.SLOPE)
                  for t in range(a.period)]
        values, modes = np.linalg.eigh(blocks)
        sea = modes[:, :, :16]
        filled.append((sea @ sea.conj().transpose(0, 2, 1)).mean(axis=0))
        pair = modes[0][:, (side*values[0] > 0) & (abs(values[0])*T < .9)]
        wave = pair @ (pair.conj().T @ raw)
        waves.append(wave/np.linalg.norm(wave)*np.exp(1j*side*p*a.separation))
    # A finite centred link derivative. The even spatial term cancels.
    delta = .007
    derivative = (spatial.spatial(8, k+delta*transverse, spatial.SLOPE)
                  - spatial.spatial(8, k-delta*transverse, spatial.SLOPE))
    vertex = derivative/(2*np.sin(delta)*spatial.SLOPE)
    np.testing.assert_allclose(vertex @ vertex, np.eye(SEATS), atol=1e-13)
    # Opposite arms at the far sheet read the quarter turn of -i times the vertex.
    orbital = np.concatenate(waves)/np.sqrt(2*a.period)
    sea = block_diag(*filled)
    signal = sea+side*np.outer(orbital, orbital.conj())
    lo, hi = np.linalg.eigvalsh(signal)[[0, -1]]
    assert lo >= -1e-13 and hi <= 1+1e-13

    def binary(density):
        total = 0.
        for sign in (-1, 1):
            taps = np.vstack((np.eye(SEATS), -sign*vertex))/np.sqrt(2)
            occupation = np.diag(taps.conj().T @ density @ taps).real
            total += sign*np.mean(2*occupation-1)/2
        return total

    assert abs(binary(sea)) < 1e-14
    assert binary(signal) == pytest.approx(source.signals(a, side, axis)[1][1, 2], abs=2e-15)


def test_withheld_geometry_and_rest_price(result):
    report = result["report"]
    for bank in ("L", "R"):
        data = report[bank]
        common = data["common"]
        assert common["period"] == 124 and common["shift"] == [51, -34]
        assert common["separation"] == 47 and common["colour_agrees"]
        assert common["held"] == [True]*5
        assert data["flip"]["unresolved"] == "Inconsistent separation"
        assert data["slip"]["unresolved"] == "Ambiguous separation"
        assert intersects(*(data[k]["rest"] for k in ("common", "flip", "slip")),
                          report["balance"]["direct"])
    assert report["balance"]["agrees"]


def test_recover_another_array_and_another_price(result):
    a = bench.Array(132, (-57, 33), 92, -.107, .75)
    report = run(a, 9077)
    for bank in ("L", "R"):
        entry = report[bank]["common"]
        assert (entry["period"], entry["shift"], entry["separation"]) == (132, [-57, 33], 92)
        assert all(entry["held"]) and entry["colour_agrees"]
        assert not intersects(entry["rest"], result["report"][bank]["common"]["rest"])
    assert report["balance"]["agrees"]


def test_holdout_tamper_and_missing_trials(result):
    rows = deepcopy(result["records"]["L"]["taps"]["common"])
    rows[1][1][2][1:] = rows[1][1][2][1:][::-1]
    check = read.reconstruct(1, rows)
    assert check["held"] == [True]*4+[False]
    assert check["period"] == 124 and check["separation"] == 47
    rows[0][0][0] = [ATTEMPTS, 0, 0]
    with pytest.raises(Unresolved):
        read.reconstruct(1, rows)
    rows[0][0][0][1] = 1
    with pytest.raises(ValueError):
        read.reconstruct(1, rows)
    with pytest.raises(ValueError):
        read.reconstruct(1, np.array(rows, float))
    with pytest.raises(ValueError):
        read.reconstruct(1, rows[:1])


def test_reject_unisolated_source():
    with pytest.raises(ValueError, match="doublet"):
        source.signals(bench.Array(coupling=4.), 1, 0)
