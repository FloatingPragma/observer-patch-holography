"""Independent checks of delayed observations and the prepared-field control."""

import json
from pathlib import Path
import numpy as np
import pytest
from scipy.special import roots_hermitenorm

from ...runner import check
from . import late, rank


def saved(module):
    return json.loads(Path(module.__file__).with_suffix(".json").read_bytes())


@pytest.mark.parametrize("module", [rank, late])
def test_replay(module):
    check(module.read(), saved(module))


def test_distinct_responses():
    early = saved(rank)
    for key in ["midpoint", "joint"]:
        trial = early[key]
        assert abs(trial["determinant"]) > 40 * trial["determinant_error"]
    for key in ["held", "echo"]:
        assert abs(early[key]["determinant"]) < 1e-13
    last = saved(late)
    for key in ["magnetic", "joint"]:
        t = last[key]
        assert abs(t["determinant"]) > 30 * t["determinant_error"]
    assert last["gain"] < 250
    assert abs(last["joint"]["last_minus_first"][4]) > 0.62
    assert max(map(abs, last["magnetic"]["last_minus_first"])) < 1e-12
    # Counts 1 and 2 at 0-3 give the same first two exposures that are
    # independently inferred a count later at 6-20.
    k, a, _, _, _ = late.settings()
    from ..joint_field.vacuum import modes

    home = modes()[1][2]
    h = -3 * k[:, a]
    second = (2 * h - k @ h)[home]
    inferred = np.linalg.solve(
        [[h[home], 0], [second, h[home]]], early["joint"]["home"]
    )
    np.testing.assert_allclose(
        inferred, last["joint"]["inferred"][:2], rtol=0, atol=2e-12
    )


def test_magnetic():
    # Average a rotation over the incident Gaussian. Propagate the two
    # initial electric and face differences explicitly, without inverting
    # the remote impulse matrix.
    from ..joint_field.vacuum import H, modes
    from .contact import prepare

    k, a, _, f, mu = late.settings()
    chart, _, c, areas, *_ = modes()
    remote = chart.index[6, 20]
    y = np.array([[0, -1j], [1j, 0]])
    v = prepare()[:2]
    s = np.diag(v.conj().T @ y @ v).real
    r, w = roots_hermitenorm(32)
    shifted = mu[1, 0] + 1.5 * (1 - k[a, a]) + r * np.linalg.norm(f[1, 0])
    p = 0.0
    for r0, w0 in zip(shifted, w, strict=True):
        z = (np.cos(r0 / 36) * np.eye(2) - 1j * y * np.sin(r0 / 36)) @ v
        p += w0 * abs(z[1]) ** 2 / w.sum()
    # D changes y by +1.5 K e_a and l by -1.5 K(I-K)e_a on the Y=+ branch.
    e = 1.5 * np.outer(k[:, a], s)
    b = -1.5 * H * np.outer(c.T @ (np.eye(len(e)) - k)[:, a] / areas, s)
    e[a] += 3 * p
    for ref in saved(late)["magnetic"]["means"]:
        b -= H * (c.T @ e) / areas[:, None]
        e += H * c @ b
        np.testing.assert_allclose(e[remote], ref, atol=2e-13, rtol=0)
