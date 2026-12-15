"""Tests of scope, count thresholds and the calibration control."""

from fractions import Fraction
import json
import numpy as np
from . import remote_volume as r


def test_integer_certificates():
    doc = json.loads(r.OUT.read_bytes())
    assert json.loads(json.dumps(r.report())) == doc
    sig = np.array([[Fraction(x) for x in row] for row in doc["sigma"]])
    assert np.all(sig[:, :40:2] == 0)
    assert list(sig[:, 1]) == [Fraction(1, 8), Fraction(17, 84)]
    z = np.array(doc["dZ_times_1e12"]) / 1e12
    assert np.min(abs(z[:, 1])) > 0.02
    tab = json.loads(r.j.OUT.read_bytes())
    assert all(len(x) == len(doc["columns"]) for x in z)
    sw = np.array([[float(Fraction(x)) for x in row] for row in tab["switch_slopes"]])
    assert np.all(sw[:, 1::2] == 0) and np.all(sw[:, -1] == 0)
    # Vary only the two entropy directions. A scalar reconstructed volume
    # always has a nonzero null vector there. A constant area cannot suffice
    # simultaneously for both ends at a common stationary volume.
    assert abs(np.linalg.det(z[:, [0, 4]])) > 7e-5
    assert np.max(abs(z[:, :8:2] @ r.j.nulls())) < 1e-12
