"""Check the lead against the signed field integral and a separate radiation reader."""

import cmath
from fractions import Fraction as F
import json
from math import asin, sqrt

import numpy as np

from . import lead as L
from . import measure as m

R = json.loads(L.OUT.read_text())


def test_direct_charge_integral(monkeypatch):
    recorded = []

    def capture(self, g, w, bias=0, delta=F(0)):
        assert bias == 0
        c, _, a = self.chart.matrices()
        U, s, _ = np.linalg.svd(c / np.sqrt(a), full_matrices=False)
        fluct = (U * (9 * s / np.sqrt(1 - s**2 / 36))) @ U.T
        # For a single free count the magnetic factors cancel, leaving
        # the characteristic function of the input electric readings.
        u = np.array(w, dtype=float)
        angle = -(2 * np.array(g, dtype=float) @ u + u @ u) / 108 - float(delta) / 3
        z = cmath.exp(1j * angle - 2 * (u @ fluct @ u) / 108**2)
        assert abs(z) > 0.78
        recorded.append(z)
        return [(1 + z.real) / 2, (1 - z.imag) / 2]

    monkeypatch.setattr(L.Lead, "arm", capture)
    d = L.run()
    assert len(recorded) == 28

    def items(obj):
        return [
            obj["bank"]["loop"],
            *(v["xy"] for v in obj["bank"]["pairs"].values()),
            obj["alternate_01"],
            obj["held"],
            obj["receiver_only"],
            obj["common"],
        ]

    assert np.max(np.abs(np.array(items(d)) - np.array(items(R)))) < 1e-12


def test_independent_archive_meters():
    m.check_readings(json.loads(json.dumps(L.run())), R)
    earlier = json.loads((L.src.HERE.parent / "ringdown" / "readings.json").read_text())
    assert (R["lead"], R["source"], R["manifest_sha256"]) == tuple(
        earlier[k] for k in ("lead", "source", "manifest_sha256")
    )
    other = next(r for r in earlier["results"] if r["vacant"] == R["receiver"])
    gain, start, end = m.decode(R["bank"])
    assert abs(gain - R["alternate_gain"]) < 1e-11
    assert abs(end - start - F(other["stationary_change"])) < 1e-11
    assert abs(3 * m.half_angle(R["held"]) - F(other["transfer"]["radiation"])) < 1e-11
    assert abs(-3 * cmath.phase(m.xy(R["held"][0])) - F(other["field_change"])) < 1e-11
    assert R["held"] == R["common"] and R["single_rest_energy"] is None
    assert abs(R["receiver_only_gap"] - R["measured_gap"] - 1 / 12) < 1e-10


def test_scope_and_errors():
    assert "02" not in R["bank"]["pairs"]
    # Neither origin nor arrival is given to the phase decoder as an energy.
    inputs = {
        k: {s: r[s] for s in ("xy", "write_squared")}
        for k, r in R["bank"]["pairs"].items()
    }
    a, b = [
        sum(inputs[m.name(i, j)]["write_squared"] for j in m.SUPPLIERS) for i in (0, 2)
    ]
    assert (a, b) == (160, 176)
    g, start, end = m.decode({"pairs": inputs, "loop": R["bank"]["loop"]})
    assert np.allclose(
        [g, start, end], [1 / 108, 355 / 1008, 391 / 1008], atol=1e-11, rtol=0
    )
    error = asin(2 * sqrt(2) * 0.001 / 0.78)
    combined = (9 / 16 * (abs(a - b) / 54 + 6) + 3) * error
    assert combined < 0.024 < 1 / 28
    assert 2 * max(r["write_squared"] for r in inputs.values()) * 0.018 < np.pi
