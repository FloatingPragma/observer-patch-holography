"""Cone boundary, independently enclosed effects and attacks on the phase protocol."""

from copy import deepcopy
from hashlib import sha256
import json
import subprocess
import sys

from flint import acb, acb_mat, arb, ctx
import numpy as np
import pytest

from . import packed_phase as p
from . import verify_packed_phase as v


def test_support_boundary():
    layers = p.schedule()
    masks = v.support(layers)
    assert [2047 ^ row[2] for row in masks[9:]] == [96, 96, 32, 32, 0]
    assert masks[13] == [511, 1984, 2047]
    for n in range(13):
        for readers in ((0,), (11,), (0, 11)):
            _, trace = p.backwards(layers, n, readers)
            assert all(5 not in active for active, _ in trace)
    _, trace = p.backwards(layers, 13, (0, 11))
    assert trace[1] == (set(), {0})  # D waits on the link reached by A.
    assert trace[9][0] == {5}
    assert p.backwards(layers[1:] + layers[:1], 12, (0, 11))[0] == 2047


def test_local_columns():
    # Direct matrix exponential on equal and unequal price orbits in both directions.
    with ctx.workprec(v.BITS):
        g = arb.pi() / 4
        for e, other in [(0, 0), (3, 4), (4, 3), (-6, -3), (2, -2), (-2, 1)]:
            h = acb_mat([[g + arb(e*e)/108, -g], [-g, g + arb(other*other)/108]])
            u = (acb(0, -1) * h).exp()
            a, b = v.coefficients(e, other)
            assert abs(a - u[0, 0]) < arb("1e-40")
            assert abs(b - u[1, 0]) < arb("1e-40")


def test_full_receipt_and_forgery(tmp_path):
    record = v.read(p.OUT)
    exact = v.compute()
    v.same(record, exact)
    record["predictions"]["N"]["registered"]["delta"][6] += 1
    with pytest.raises(ValueError):
        v.same(record, exact)
    bad = tmp_path / "forged.json"
    for text in ('{"x":0,"x":1}', '{"x":NaN}', '[Infinity]', '[1.0]', '[1e999]'):
        bad.write_text(text)
        with pytest.raises(ValueError):
            v.read(bad)
    changed = deepcopy(exact)
    spec = changed["inputs"]
    layers = spec["guide"]["layers"]
    layers[0], layers[1] = layers[1], layers[0]
    spec["layers_sha256"] = sha256(json.dumps(layers, separators=(",", ":")).encode()).hexdigest()
    bad.write_text(json.dumps(changed))
    run = subprocess.run([sys.executable, "-B", v.__file__, bad], capture_output=True, text=True)
    assert run.returncode != 0 and "receipt differs" in run.stderr
    for key, value in (("stop", 12), ("placements", [0, 2]), ("bits", True),
                       ("joint_floor_ppm", {"N": 0, "P": 0})):
        with pytest.raises(ValueError):
            v.same({**exact["inputs"], key: value}, v.inputs())


def test_orthogonal_exchange_marks():
    # Keep both records of a mixed gate. Summing over the unread mark
    # retains the population transfer and destroys the interference term.
    a, b = map(complex, v.coefficients(0, 0))
    stay, move = a * np.eye(2), b * np.eye(2)[::-1]
    coherent = []
    for z in (1j, -1j):
        state = np.array([1, z]) / np.sqrt(2)
        marked = abs(stay @ state)**2 + abs(move @ state)**2
        p.close(marked, [0.5, 0.5])
        coherent.append(abs(((stay + move) @ state)[0])**2)
    p.close(coherent, [0, 1])


def test_occupancy_includes_neutral_upper():
    words = np.zeros((4, 12), int)
    words[:, [0, 11]] = [[0, 0], [0, 4], [4, 0], [4, 4]]
    masks = p.masks(words)
    np.testing.assert_array_equal(masks[:4], np.eye(4, dtype=bool))
    charged = np.array([0, 1, 1, 1, 0, -3])[words] != 0
    assert not charged.any() and masks[-1].sum() == 1


@pytest.mark.parametrize("side", "NP")
def test_signed_arms(side):
    record = v.read(p.OUT)["predictions"][side]
    p.native(side, p.schedule(), record)
    live = record["registered"]
    assert live["at_12"]["plus"] == live["at_12"]["minus"]
    assert live["at_12"]["plus_i"] == live["at_12"]["minus_i"]
    assert live["plus"][6] > live["minus"][6]
    assert live["plus_i"][6] > live["minus_i"][6]
    assert live["delta"][4] > 0 and live["delta"][5] == 0
    assert record["paused"]["plus"][6] == record["paused"]["minus"][6] == 0
    assert abs(record["unpriced"]["delta"][6] - record["omit_incoming"]["delta"][6]) > 2
    # Orthogonal placement marks remove h. Reversing the relative sign
    # instead reverses the contrast. Neither reproduces the signed arms.
    u, w, real, imag = live["effects"][6]
    h = np.array([[u, real + 1j*imag], [real - 1j*imag, w]]) / v.UNIT
    for name, phase in p.SETTINGS.items():
        z = np.array([1, phase]) / np.sqrt(2)
        rho = np.outer(z, z.conj())
        dephased = rho * np.eye(2)
        p.close(np.trace(h @ dephased), live["mixture"][6] / v.UNIT)
        p.close(np.trace(h @ rho), live[name][6] / v.UNIT)
        with pytest.raises(AssertionError):
            p.close(np.trace(h @ dephased), live[name][6] / v.UNIT)
    with pytest.raises(AssertionError):
        p.close(2 * h[0, 1].imag, (live["plus_i"][6] - live["minus_i"][6]) / v.UNIT)
    with pytest.raises(AssertionError):
        p.close(-2 * h[0, 1].real, live["delta"][6] / v.UNIT)
