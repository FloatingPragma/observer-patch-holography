"""Cross-current tomography, unchanged-profile kicks and altered-rate controls."""

import json
from pathlib import Path

import numpy as np
import pytest

from ....runner import check
from . import guide, impulse as m, modes
from .test_emission import fibre
from .test_spectrum import INERTIA

DATA = json.loads(Path(m.__file__).with_suffix(".json").read_bytes())


def test_kicks_and_transition():
    check(m.read(), DATA)
    assert DATA["electron_rest_energy"] is None and DATA["cut"] == 4925
    with pytest.raises(ValueError, match="Four"):
        m.cross_current([[.5, .5]]*3)
    for panel in DATA["panels"]:
        lo, hi = panel["predicted"]
        a, b = panel["measured"]
        assert lo < a < b < hi < panel["pulse"][0]
        # The partner alone overestimates the magnitude of both curvatures.
        for key, bounds in zip(("first", "second"), INERTIA[panel["field"]], strict=True):
            assert panel["partner"][0] > max(abs(1/float(x)) for x in bounds)+.04
            first, *_, last = panel[key]["response"]
            assert .270 < first[0] < first[1] < .307
            if key == "first":
                assert last[1] < -.61
            else:
                assert .45 < last[0] < last[1] < 1.37


def test_independent_response_on_the_repeated_interior():
    for panel in DATA["panels"]:
        f = panel["field"]
        idx, _, u = fibre(f, np.pi, sweeps=m.STOP)
        _, _, half = fibre(f, np.pi/2, sweeps=m.STOP)
        _, _, zero = fibre(f, 0, sweeps=m.STOP)
        centre = (zero+u)*.5
        du = centre-half
        profiles = list(modes.candidates(f, np.pi))
        columns = np.array([[v[x+guide.X, x+guide.X+r]*np.sqrt(guide.CELLS)
                             if abs(r) <= modes.REACH else 0 for x, r in idx]
                            for v in profiles]).T
        current = 1j*(u @ columns).conj().T @ (du @ columns)
        assert np.max(abs(current-current.conj().T)) < 1e-10
        a, b = panel["measured"]
        assert a < abs(current[0, 1])**2 < b
        rows = [panel["first"], panel["second"]]
        for j, t in enumerate((m.KICK, -m.KICK)):
            _, _, turn = fibre(f, np.pi+t, sweeps=m.STOP)
            vel = du*np.cos(t)+(zero-u)*(.5*np.sin(t))
            v = columns.copy()
            v[[i for (_, r), i in idx.items() if abs(r) > 72]] = 0
            v /= np.linalg.norm(v, axis=0)
            for n in range(m.STOP):
                out = turn @ v
                values = np.diag(1j*out.conj().T @ (vel @ v)).real
                for a, record in zip(values, rows, strict=True):
                    right = record["right"][j]
                    assert abs(a-m.CELLS*(right[n+1]-right[n])) < 5e-9
                v = out


def test_same_phase_kick_with_exchange_halved():
    chart, _ = guide.wiring()
    for f in (-1, 0):
        device = guide.Guide(chart["layers"], f, guide.RATE/2)
        panel = next(row for row in DATA["panels"] if row["field"] == f)
        for key, v in zip(("first", "second"), modes.candidates(f, np.pi), strict=True):
            raw = m.spread(v)
            a, b = [m.series(device, raw, t, 3) for t in (m.KICK, -m.KICK)]
            assert a[0] == b[0]
            slope = m.CELLS*np.diff(np.subtract(a, b))/(2*m.KICK)
            assert .28 < slope[0] < .31
            assert slope[2] < -.06 and panel[key]["response"][2][0] > .10
