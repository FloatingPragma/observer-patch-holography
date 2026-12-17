"""Two calibrated pulse returns, the sharp electric transfer and an angular check."""

from itertools import pairwise, permutations
from math import pi

import networkx as nx
import numpy as np

from . import beam_field as b
from .test_motion import same, saved


def test_operator_on_every_input():
    # The three odd readings and one commutator suffice even on a
    # general input. Permutation entries and the coefficients are dyadic.
    eye = np.eye(27)
    x, y, z = [
        eye.reshape(3, 3, 3, 27).swapaxes(i, j).reshape(27, 27)
        for i, j in [(0, 1), (0, 2), (1, 2)]
    ]
    k = -1j * (x @ y - y @ x) / 4
    p, q, r = [(eye - e) / 2 for e in [x, y, z]]
    turn = [(eye + 1j * e) / (1 + 1j) for e in [y, x, y]]
    v = turn[2] @ turn[1] @ turn[0]
    assert np.array_equal(
        v.conj().T @ p @ v, -p / 8 + 3 * q / 4 + 3 * r / 8 + 3 * k / 4
    )
    arms = saved("beam_probe")["arms"]
    for name in ["hidden-", "hidden+", "blank"]:
        assert b.source(arms[name]) == b.Q(arms[name]["chi"])


def test_terminal_support_and_spatial_filter():
    # A vacancy can remain or cross. Check all six stops, including
    # when the fourth class could first contaminate the measurement.
    at = {"V"}
    for e in ["GI", "GH", "VH"] * 2:
        if at.intersection(e):
            at.update(e)
    assert at == set("VHG") and at.union("GI") == set("VHGI")
    doc = saved("beam_field")
    p = saved("phase_chart")["support"]
    sites = saved("beam_probe_contact")["holders"]
    eye = np.vstack([np.eye(202), np.zeros(202)])
    C = np.stack([eye[i] - eye[j] for *_, i, j in p["field"]])
    # Spatial evaluation on the weighted chart, without any time steps.
    L = (C.T @ C) / np.array(p["areas"])[:, None]
    T = np.eye(202) - L / 36
    operator = (C @ T @ T) / np.array(p["areas"])[None, :]
    pulse = np.zeros(202)
    for j, k in enumerate("VHGI"):
        if j:
            a = sites["VHGI"[j - 1]]
            h = sites[k]
            (n,) = [n for n, (x, _, y, *_) in enumerate(p["field"]) if {x, y} == {a, h}]
            pulse += C[n] * (1 if p["field"][n][0] == a else -1)
        for rec in doc["receivers"].values():
            (s,) = [i for i, row in enumerate(p["field"]) if row[:2] == rec["seam"]]
            assert abs(operator[s] @ pulse - b.signed(rec["pilots"][k])) < 1.41e-6
    pilot = doc["receivers"]["A"]["pilots"]
    assert pilot["V"][0] == pilot["H"][0] and pilot["G"][0] != pilot["H"][0]


def test_transfer_and_invisible_controls():
    raw = saved("beam_field")
    report = saved("beam_field_score")
    same(b.make(), report)
    for lab, d in raw["receivers"].items():
        for p in permutations(range(3)):
            out = b.invert({**d, "trials": [d["trials"][n] for n in p]})
            assert out["decoded"] == [raw["opened"][n] for n in p]
        reg = report["receivers"][lab]
        assert reg["residual"] < 4.06e-7
        assert abs(reg["difference"]["G"]) < 1e-6
        assert abs(reg["signed_change"] - reg["forecast"]) < 6e-9
    assert report["failure_bound"] < 5e-23


def test_regular_copy_exterior():
    # Dual unit triangles are holders. One fixed lower off the release
    # path and three outward currents leave all three internal seams at zero.
    def tri(x, y):
        return frozenset(((x, y), (x + 1, y), (x, y + 1)))

    def inv(x, y):
        return frozenset(((x + 1, y + 1), (x + 1, y), (x, y + 1)))

    g = nx.Graph()
    for x in range(-2, 3):
        for y in range(-2, 3):
            for t in [inv(x, y), inv(x - 1, y), inv(x, y - 1)]:
                g.add_edge(tri(x, y), t)
    path = [tri(1, 0), inv(0, 0), tri(0, 0), inv(0, -1)]
    assert [len(a & b) for a, b in pairwise(path)] == [2, 2, 2]
    g.remove_edges_from(pairwise(path))
    sink = inv(-1, 0)
    for a in path[:-1]:
        keeper = nx.shortest_path(g, a, sink)
        assert set(keeper) & set(path) == {a}


def test_fourier_sign_against_real_step():
    # Compare a different discretization with no high momentum truncation
    # at the first tabulated mesh. The hexagonal walk moves with weight
    # 1/36 to each of the six neighbours at each application of the filter.
    r = 16
    side = 320
    x = np.zeros((side, side))
    x[0, 0] = x[0, 6] = 1
    x[1, 0] = x[1, 6] = -1
    # Use cyclic convolution via an independently tabulated one-step kernel.
    u = np.zeros_like(x)
    u[0, 0] = 30 / 36
    for i, j in [(1, 0), (0, 1), (1, -1)]:
        u[i, j] = u[-i, -j] = 1 / 36
    y = np.fft.ifft2(np.fft.fft2(x) * np.fft.fft2(u) ** (24 * r * r)).real
    raw = saved("beam_field_score")
    first = raw["prepared_limit"]["panels"][0]
    gain = sum(np.sqrt(1 - np.array([-0.75, -0.25, 0.25, 0.75]) ** 2)) / (2 * pi)
    from .sky_signal import NORM

    for k, i, j in [("local", 0, 2), ("spare", 2 * r, 0)]:
        value = (y[i, j] - y[i + 1, j]) * NORM * r**3.5 * gain * raw["shift"]
        assert abs(value - first[k]) < 1e-16
    assert abs(raw["prepared_limit"]["limit"] - 1.46079518e-6) < 1e-15
