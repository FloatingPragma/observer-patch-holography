"""Survey symmetry, direct edge dynamics and receiver-only checks."""

from fractions import Fraction as Q
import json
import numpy as np
import pytest
from model.candidate_laws.reciprocal_seam.openwave.row_27.phase_source.stationary.clock.transfer import (
    HERE,
    PORTS,
    THETA,
    Detector,
    Survey,
    launch,
    history,
    setup,
)
from model.candidate_laws.reciprocal_seam.openwave.row_27.phase_source.stationary.clock.line import (
    shell,
)


DATA = json.loads((HERE / "readings.json").read_text())


def test_dark_symmetry():
    s = Survey(4)
    g = s.dual
    # The extension carries all oriented triangles, including those across
    # the other eleven pentagons. No continuum symmetry assumption.
    mirror = {0: 0, 1: 2, 2: 1}
    edges = [(0, 1), (0, 2)]
    while edges:
        a, b = edges.pop()
        opposite = set(g[a]) & set(g[b])
        fresh = opposite - mirror.keys()
        if fresh:
            (c,) = fresh
            other = set(g[mirror[a]]) & set(g[mirror[b]])
            (image,) = other - {mirror[j] for j in opposite if j in mirror}
            mirror[c] = image
            edges.extend([(a, c), (b, c)])
    assert set(mirror) == set(g)
    assert all(mirror[mirror[f]] == f for f in g)
    assert all(mirror[b] in g[mirror[a]] for a, b in g.edges())
    assert (mirror[0], mirror[289], mirror[10]) == (0, 289, 14)
    U = shell(s)
    assert np.array_equal(U[PORTS], np.array([[-1, -1], [-1, 1]] * 2))
    # Test the projection with the original corners and actual seam signs.
    degree = np.array([len(s.full.curl[f]) for f in range(len(U))])
    assert np.array_equal(U.T @ (degree[:, None] * U), np.diag([11520, 5760]))
    sides = s.full.sides[s.full.index[512, 768]]
    assert np.array_equal(sum(4 * p * U[f] for f, p in sides), [12, 0])


@pytest.mark.collider
def test_chart():
    s, meta = setup()
    assert meta["gap"] == DATA["gap"] and meta["paths"] == DATA["paths"]
    det = Detector(s)
    a, b = [launch(det, f)[1] for f in PORTS[:2]]
    k = np.zeros_like(a)
    k[det.idx[512, 768]] = 4
    # Four launch records plus the full-swap pilot, evolved by the
    # independent Collider first-order step on every electric contact.
    E = np.column_stack([a + b, a + b, a - b, a - b, k])
    B = np.zeros((det.ch.F, 5))
    ports = [det.faces[i] for i in PORTS]
    N = DATA["links"]
    sim = history(s, meta["gap"], 64)
    for t in range(64):
        means = B[ports]
        assert abs(means[:, 4] - sim[t, :, 2]).max() < 1e-12
        if t in DATA["samples"]:
            ref = np.array(DATA["samples_raw"][DATA["samples"].index(t)]) / DATA["bins"]
            assert abs(means[2:, :4].T - ref).max() < 1e-12
        inc = means[0, 4] + means[1, 4]
        value = -meta["gap"] * np.sin(inc / 18) / (2 * N)
        E[:, :2] += np.outer(k, [value, -value])
        det.step.step(E, B)


def test_receiver():
    def read(label):
        mag = np.array(DATA[label]) / DATA["moment_scale"]
        return mag[..., 0] + 1j * mag[..., 1]

    z = read("two_windows")
    plant = read("control_high")
    assert min(abs(z).ravel()) > 0.00279

    def rate(hi, lo):
        return 2 * np.angle((hi[1] / hi[0]) / (lo[1] / lo[0]))

    raw = rate(z[:, ::2], z[:, 1::2])
    control = rate(plant, z[:, 1::2])
    N = DATA["links"]
    assert np.max(abs(raw - DATA["bright_dark_normal"])) < 3e-11
    assert np.max(abs(control - DATA["bright_dark_control"])) < 3e-11
    assert np.max(abs(control - raw + N * THETA * 2**-32)) < 1e-9
    assert np.max(abs(raw[1])) < 1e-14
    # Difference from the exact bright-line rate derived directly from the
    # projection of the swap on the two free modes.
    alpha = Q(12**2, 1920) * Q(1, 36 * 6)
    assert alpha == Q(1, 2880)
    expected = -float(alpha) * DATA["gap"] / np.sqrt(5)
    assert np.max(abs(np.array(DATA["weak"]) - expected)) < 1e-10
    assert np.max(abs(raw[0] - expected)) < 2e-9
    assert 8 * 3024 * N * Q(1, 2**65) / Q(279, 100000) < Q(124, 10**9)
