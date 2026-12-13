"""Compare the driven recurrence with the observed cuts and a positive interpolation."""

import json
from pathlib import Path

import numpy as np

from . import cut_action as t
from .test_nine_scale import response


def test_direct_record():
    doc = json.loads(Path(t.__file__).with_suffix(".json").read_bytes())
    t.verify(t.read(), doc)
    for label in "NP":
        for row in doc[label]:
            y = np.array(row["reports"]) / doc["probe_unit"]
            a = np.array(row["predicted"]) / doc["unit"]
            assert np.max(abs((y[:, :, 0] - y[:, :, 1]) / (2 * t.EPS) - a)) < 1e-7


def test_harmonic_response():
    for label, c in zip("NP", (4, 5), strict=True):
        d, h = t.modes(c)
        omega = d % (2 * np.pi)
        # H=sqrt(2 |sin d|) times the two real columns.
        for p in (0, 1):
            b = h[p::2]
            for k in range(1, 5):
                r = response(label, p, k)
                w = np.zeros_like(d)
                take = abs(np.sin(d)) > 1e-12
                w[take] = np.sin(k * omega[take]) / abs(np.sin(d[take]))
                alt = np.einsum("imq,m,jmq->ij", b, w, b)
                assert np.max(abs(r - alt)) < 1e-8
                principal = np.einsum("imq,m,jmq->ij", b, abs(w) if k == 1 else w, b)
                if k == 1:
                    assert np.linalg.norm(r - principal) > 0.01
                if k == 3:
                    x = response(label, p, 1)
                    y = response(label, p, 2)
                    assert np.linalg.norm(r - (y @ np.linalg.solve(x, y) - x)) > 1.0
