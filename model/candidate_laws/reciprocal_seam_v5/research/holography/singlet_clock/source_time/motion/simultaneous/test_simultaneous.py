"""Check the combined generators, native elapsed distribution and material predictions."""

import json

import numpy as np
import pytest
from scipy.linalg import expm

from .... import charge
from ....dimer import trees
from ... import ticks
from .. import audit, reader
from . import apparatus as app
from . import compare, decode, run


@pytest.mark.collider
def test_columns():
    assert app.collider() == json.loads((app.HERE / "columns.json").read_bytes())


def test_clock_block():
    # A single neutral among six seats, and two orientations of the HY mark.
    for i, (m, omega) in enumerate(app.oscillators()):
        h = np.diag([i*i, (i+1)**2])/108 + np.pi/4*np.array([[1, -1], [-1, 1]])
        assert abs(omega-(h[1, 1]-h[0, 0])) < 2e-14
        np.testing.assert_allclose(m, expm(-1j*h), rtol=0, atol=1e-13)
        if i not in (0, 40, 84):
            continue
        edges = [(j, j+1) for j in range(7)]
        labels = [4, 0, 0, 0, 0, 0, 1, 4]
        s = charge.release.Sector(edges, dict(enumerate(labels)), [0]*6+[-i])
        keep = [s.words.index(tuple(4*int(z == x) for z in range(6))+hy)
                for x in range(6) for hy in ((1, 4), (4, 1))]
        rest = np.setdiff1d(np.arange(len(s.words)), keep)
        for j in (0, 1, 2, 3, 4, 6):
            g = s._generator((j,))
            assert not g[np.ix_(rest, keep)].any()
            ideal = np.kron(np.eye(6), h if j == 6 else np.diag(np.diag(h)-np.pi/4))
            if j != 6:
                delta = np.eye(6)[j]-np.eye(6)[j+1]
                ideal += np.pi/4*np.kron(np.outer(delta, delta), np.eye(2))
            np.testing.assert_allclose(g[np.ix_(keep, keep)], ideal, atol=1e-13, rtol=0)
        assert s._generator((5,))[np.ix_(rest, keep)].any()


def generating_law(level):
    # Reconstruct the duration polynomial by direct return summation in Fourier space.
    size, lead, k = app.WINDOWS[level]
    z = .98*np.exp(2j*np.pi*np.arange(2048)/2048)
    a = b = e = 0
    for word in ("01", "0001011"):
        p = ticks.shared.joint(word)
        seats = np.array([[0, 1, 3], [2, 4, 5]])
        positive, negative = np.sum(p[..., None]*z**seats[..., None], axis=1)
        same = (positive**2+negative**2)*z**(21+len(word))/2
        a += (positive+negative)**2*z**(21+len(word))*((1+z)/2)**2/2
        b += same*((1+z)/2)**2
        e += same*((1-z)/2)**2
    tick = 1-(1-a)*np.sqrt(1-e)/np.sqrt(1-b)
    points = lead//2+np.arange(1, size+1)
    return (np.fft.fft(tick**k)/len(z)).real[points]/.98**points


def test_elapsed():
    for level in app.WINDOWS:
        law = app.dates(level)
        # Discrete Fourier aliasing: damp the argument below one in the
        # independent calculation to suppress much later stops.
        np.testing.assert_allclose(law, generating_law(level), atol=1e-10, rtol=0)
        data = decode.read(level)
        flight = decode.experiment(data)
        assert max(abs(law-flight.mass)) < flight.coefficient_error < 7e-7
        assert abs(1-law.sum()-data["missed"]/data["copies"]) < reader.allowance(data["copies"])
        assert abs(1-flight.mass.sum()-data["missed"]/data["copies"]) < 1e-5
        with pytest.raises(ValueError, match="Unresolved tick"):
            flight.lists(2, 1, 2)


def test_reproduction():
    total = 0
    for template in trees.trees():
        data = run.run(template.line())
        assert data == decode.read(template.path.level)
        total += sum(np.size(data[k]) for k in ("calibration", "scans", "copied", "moments", "missed"))
    assert total < reader.LIMIT


def test_controls():
    data = decode.read(4)
    e = reader.allowance(data["copies"])
    with pytest.raises(ValueError, match="charge fringe"):
        decode.calibration(np.array(data["copied"])/data["copies"], e)
    with pytest.raises(ValueError, match="charge fringe"):
        decode.calibration(np.ones((5, 5)), e)
    with pytest.raises(ValueError, match="Insufficient clock settings"):
        decode.resolve(data["calibration"][:10], data["scans"][:10], data["copies"], data["pairs"])


def test_transfer():
    shifted = 0
    checked = 0
    for level, period, n in ((202, 4, 18), (4, 5, 96)):
        first, last = audit.WINDOWS[level]
        data = decode.read(level)
        flight = decode.experiment(data)
        v, e = flight.lists(period, first, last)
        late, error = flight.lists(period, first, last, shift=1)
        for word in ("01", "0001011"):
            ref, width = compare.earlier(level, word)
            assert np.all(abs(v-ref) <= e+width)
            checked += ref.size
            shifted += int(np.sum(abs(late-ref) > error+width))
        speed, radius, chi, r = compare.slopes(data, flight, first, last, period, n)
        assert radius.max() < .0046 and r.max() < (.0018 if level == 202 else .16)
        assert np.all(speed[0]-radius[0] > .77)
        assert speed[1, 1]-radius[1, 1] > 1
        assert speed[1, 0]+radius[1, 0] < .12
        assert np.all(chi[0, 0]+r[0, 0] < 0) and np.all(chi[0, 1]-r[0, 1] > 0)
        if level == 4:
            assert np.all(abs(chi[0])-r[0] > 9.5)
            assert np.all(abs(chi[0, :, 0]-chi[0, :, 1]) < r[0].sum(axis=1))
    assert checked == 2508 and shifted == 1778
