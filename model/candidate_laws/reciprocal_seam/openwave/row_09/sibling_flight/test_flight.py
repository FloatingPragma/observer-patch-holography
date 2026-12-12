"""Reconstruct both apertures from charge, gain, graph and waiting law."""

from fractions import Fraction as F
import json
from pathlib import Path

import numpy as np
import pytest

from . import measure


def diagonalize(gain, bias, time, n, fault):
    h = np.diag(np.arange(n) * float(bias))
    for k in range(n-1):
        v = np.eye(n)[k] - np.eye(n)[k+1]
        h += np.outer(v, v) * float(gain) / (4 if k and fault else 2)
    eig, basis = np.linalg.eigh(h)
    z = np.outer(basis[0], basis[0]) / (1+1j*time*(eig[:, None]-eig[None, :]))
    return basis @ z @ basis.T


def test_closed_form_and_held():
    data = json.loads((Path(__file__).parent / "readings.json").read_text())
    for f, groups in data["by_initial_thirds"].items():
        for channel in ("upper", "lower", "slow_lower"):
            panel = groups[channel]
            delta = F(0) if channel == "upper" else F((int(f)+3)**2-int(f)**2, 36)
            j = F(1,16) if channel == "slow_lower" else F(1)
            y = j / (1 + delta**2 + j**2)
            assert F(panel["arrival"]) == j*y/2
            assert F(panel["imaginary_plus"]) == (1+y)/2
            assert F(panel["real_plus"]) == (1+delta*y)/2
            assert F(panel["inferred_bias"]) == delta
            assert F(panel["inferred_gain"]) == j
            for wait, row in panel["held"].items():
                for name in ("arrivals", "second_contact_half_gain"):
                    values = [F(s) for s in row[name]]
                    assert sum(values) == 1
                    recon = diagonalize(j, delta, int(wait), 3, name != "arrivals")
                    np.testing.assert_allclose(np.diag(recon), list(map(float, values)), atol=1e-13, rtol=0)


def test_ambiguity_and_broken_reciprocal_record():
    with pytest.raises(ValueError, match="Ambiguous"):
        measure.infer(0, 0, 0)
    track = measure.small_track()
    track["rows"][0]["electric"][0] += 3
    with pytest.raises(ValueError, match="Reciprocal flux"):
        measure.survey(track)


def test_common_offset_cancels():
    h = measure.path(measure.Q(1), measure.Q(1,4))
    r = measure.averaged(h)
    for f in (measure.Q(1,1000), measure.Q(1,2), measure.Q(9,10)):
        same_pair = h + f*measure.eye(3) + (1-f)*measure.eye(3)
        assert measure.averaged(same_pair) == r
