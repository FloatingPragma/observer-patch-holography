"""Compare the two active-versus-parked prices on fresh three-seat copies.

Use only 01,12 in priority order, with every other link frozen. A lower at 2
waits through the first 01, so four writes give the 12,01,12 return up to a
global phase. An extra fee is a sensitivity control, absent in the native law.
"""

import json
from math import acos, atan2, cos, hypot, sin

import numpy as np
from scipy.linalg import expm

from . import blind_gap as b


def _read(h01, h12):
    a, c = (expm(-1j * h) for h in (h01, h12))
    return np.array([abs((a @ c @ a)[0, 0]) ** 2, abs((c @ a @ c)[2, 2]) ** 2])


def _price(r, field):
    # With the fee only on the middle active contact, the two return
    # amplitudes up to common phase are z² and -p exp(-i mean) conj(z).
    # A fee on the outer two writes cancels between the alternatives.
    g = b.sg.dynamics.RATE
    bias = (2 * field + 3) / 72
    t = hypot(g, bias)
    p = (g * sin(t) / t) ** 2
    phase = atan2(bias * sin(t) / t, cos(t))
    cosine = ((1 - p) ** 2 + p**2 * (1 - p) - r) / (2 * p * (1 - p) ** 1.5)
    # Short branch, 0 < mean + 3 phase < pi on these settings.
    return acos(cosine) - 3 * phase - t


def test_opposite_waits_isolate_a_contact_fee():
    packet = json.loads(b.sg.INPUT.read_bytes())
    assert packet["manifest"] == b.sg.PIN and packet["packet_sha256"] == b.sg.SOURCE
    fee = 0.006
    checked = set()
    for src in packet["sources"]:
        for arm in src["settings"]:
            if arm["pattern"] != "uniform":
                continue
            full, order = b.sg.guide(src, arm)
            sites = src["path"][-8:-5]
            edges = list(zip(sites[:-1], sites[1:], strict=True))
            keys = [full.edges.index(edge) for edge in edges]
            assert keys[0] < keys[1]
            fields = [full.fluxes[order[0]][k] for k in keys]
            f = arm["f"]
            assert fields == [f, -3 - f]
            tri = b.sg.dynamics.Sector(
                edges, dict.fromkeys(sites, 0) | {sites[0]: 5}, fields
            )
            assert tri.layers == ((0,), (1,))
            assert [tri.owners[w.index(5)] for w in tri.words] == sites
            a, c = (tri._generator(layer) for layer in tri.layers)
            native = _read(a, c)
            for j, n in ((0, 3), (2, 4)):
                direct = abs(tri.evolve(n, np.eye(3)[j])[j]) ** 2
                assert abs(direct - native[j // 2]) < 1e-13
            assert abs(native[0] - abs(full.evolve(3)[order[0]]) ** 2) < 1e-13
            k = np.linalg.eigvalsh(a[:2, :2])[0] - a[2, 2]
            assert abs(k - (np.linalg.eigvalsh(c[1:, 1:])[0] - c[0, 0])) < 1e-13
            assert abs(native[0] - native[1]) < 1e-13
            changed = _read(a + fee * np.diag([1, 1, 0]), c)
            assert abs(changed[0] - native[0]) < 1e-13
            assert 0.00117 < changed[1] - native[1] < 0.00178
            for r, target in zip(changed, (k, k + fee), strict=True):
                assert abs(_price(r, f) - target) < 1e-13
            checked.add((src["group"], src["entry"], f))
    assert len(checked) == 36
