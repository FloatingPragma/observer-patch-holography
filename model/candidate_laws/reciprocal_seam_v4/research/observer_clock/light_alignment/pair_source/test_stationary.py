"""Check the compressed receiver protocol by full propagation and direct modes."""

import numpy as np
import pytest
from scipy.linalg import expm

from . import fringes as fr, source as s, stationary as m


def direct(f, side):
    a, b = [s.transport(f, -3, side, n) for n in (0, 1)]
    first = expm(-1j*a)
    values, v = np.linalg.eig(expm(-1j*b) @ first)
    w = first @ v
    cost = ((v.conj()*(a @ v)).sum(axis=0)+(w.conj()*(b @ w)).sum(axis=0)).real/2
    h = np.diag(s.transport(f, -3, side, None))
    field = h @ (abs(v)**2+abs(w)**2)/2
    return values, cost, field, abs(v)**2


@pytest.mark.parametrize("f", s.FIELDS)
def test_all_lines_and_calibration(f):
    chosen = []
    for side, arm in enumerate(s.ARM):
        data = m.records(f, side)
        tilt = None if f is None else (6*f+9)/(2*s.UNIT)
        native = m.infer(data, len(arm), tilt)
        measured = m.infer(data, len(arm), tilt, 1e-11)
        assert measured["held_error"] < 1e-11
        chosen.append(measured["lines"][0])
        z, cost, field, hits = direct(f, side)
        assert len(z) == len(measured["lines"])
        for j, line in zip(np.argsort(cost), measured["lines"], strict=True):
            assert abs(np.exp(-2j*line["phase"])-z[j]) < 1e-11
            assert abs(line["work"]-cost[j]) < 1e-11
            assert abs(line["field"]-field[j]) < 1e-11
            for key, (x, error) in line["hits"].items():
                assert abs(x-hits[int(key[4:]), j]) < min(error, 1e-11)
        # Reconstruct again from displaced complex readings, without
        # supplying the exact multipliers or the eigenvectors.
        rng = np.random.default_rng(3121+side)
        varied = {k: row+1.4e-8*np.exp(2j*np.pi*rng.random(row.shape))
                  for k, row in data.items()}
        displaced = m.infer(varied, len(arm), tilt)
        for row in displaced["lines"]:
            near = abs(np.exp(-2j*row["phase"])-z)
            j = near.argmin()
            assert near[j] < row["radius"]
            assert abs(row["work"]-cost[j]) < row["error"]
        with pytest.raises(ValueError):
            m.infer(data, len(arm), tilt, eps=.01)
        assert native["lines"][0]["error"] < .00002
    x, y = chosen
    assert x["work"]-x["error"] > y["work"]+y["error"]
    if f is None:
        assert x["hits"]["hit_0"][0] > .51
        assert x["hits"]["hit_9"][0] < .000006
    else:
        low = fr.harvest(f, 0)["net"]
        assert x["work"]+x["error"] < low


def test_source_copy_and_disabled_exchange():
    zero = fr.detector(np.ones(6))
    for f in (-1, None):
        data = m.records(f, 0)
        for n in (0, 1, 3, 5):
            amp = fr.words(f, [(0, None), (1, None)]*n)
            assert abs(fr.read(fr.detector(amp), zero)-data["ordinary"][n]) < 1e-12
        # Disabled exchanges leave the root sharp for all holding times.
        root = np.eye(10)[0]
        u = expm(-1j*s.transport(f, -3, 0, None))
        np.testing.assert_allclose(u @ root, root, atol=1e-14)
        with pytest.raises(ValueError, match="span"):
            m.filters(np.ones(2*m.WINDOW, complex), 10)


def test_second_visit_and_forward_postselection():
    # Directly apply the full contact with a diagonal sign between visits.
    for f in (-1, None):
        n = len(s.RIGHT)
        actual = m.records(f, 1)
        for i, j in ((0, 0), (3, 5)):
            col = [1.]
            for q in s.CHARGES:
                a, b = [expm(-1j*s.transport(f, q, 1, visit)) for visit in (0, 1)]
                x = np.eye(n, dtype=complex)[0]
                for step in range(i+j+1):
                    x = a @ x
                    if step == j:
                        x[1::2] *= -1
                    x = b @ x
                col.append(x[0])
            sample = fr.read(fr.detector(np.array(col)), fr.detector(np.ones(6)))
            assert abs(sample-actual["field_b"][i, j]) < 1e-12
