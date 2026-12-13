"""Isolate the duration contribution when positive ranks three and four meet."""

from fractions import Fraction as F

import numpy as np

from . import escape as e
from . import rank_gap as r


def limits():
    g = F(31415, 40000)
    a = F(31416, 40000) ** 2 + F(1, 6) ** 2
    assert (g * (1 - a / 6 + a**2 / 120 - a**3 / 5040)) ** 2 > F(49, 100)
    assert F(17, 10) + F(17, 7) * F(51, 100) < 6 * F(49, 100)
    geom = [sum(6**j for j in range(i + 1)) for i in range(7)]
    weights = [(g + h) // 2 for g, h in zip(geom, reversed(geom), strict=True)]
    extra = 7 + 6 * sum(geom[:-1])
    return dict(
        weights=weights,
        transient=extra,
        first_hit_mean=str(extra + max(weights) * F(9, 4)),
    )


def gram(x):
    y = x.reshape(-1, 6)
    return y.conj().T @ y


def rates(layers, data, src):
    words, _, _, cuts = data
    swaps, d = e.projection()
    active = [(np.eye(5) + s - 1j * (np.eye(5) - s)) / 2 for s in swaps]
    quiet = active.copy()
    quiet[2] = np.eye(5)
    sites = np.nonzero(words == 1)[1].reshape(-1, 6)
    phase = np.exp(-1j * (cuts**2).sum(1) / 108)[:, None, None]
    x = src.copy()
    ref = src.copy()
    meet, odd, both = np.zeros((3, 6, 6), complex)
    for layer in layers:
        x *= phase
        ref *= phase
        for j in layer:
            mark = (sites[:, 2] == j) & (sites[:, 3] == j + 1)
            if mark.any():
                y = x[mark]
                meet += gram(y)
                odd += gram((y - swaps[2] @ y) / 2)
                both += gram(y) - gram(d @ y)
            e.m.gate(j, data, active)(x)
            e.m.gate(j, data, quiet)(ref)
            if mark.any():
                both += gram(x[mark]) - gram(d @ x[mark])
    relative = ref.reshape(-1, 6).conj().T @ x.reshape(-1, 6)
    np.testing.assert_allclose(relative, gram(src) - (1 + 1j) * odd, atol=1e-13, rtol=0)
    out = dict(
        meeting=meet,
        odd=odd,
        octet_half=both / 2,
        minus=gram((ref - x) / 2),
        octet_before=gram(src) - gram(d @ src),
        octet_after=gram(x) - gram(d @ x),
        no_cross_octet=gram(ref) - gram(d @ ref),
    )
    return out


def record(forms):
    probes = list(np.eye(6))
    for i in range(6):
        for j in range(i + 1, 6):
            probes.extend((probes[i] + z * probes[j]) / np.sqrt(2) for z in (1, 1j))
    return {
        key: [round(float((v.conj() @ h @ v).real) * 10**9) for v in probes]
        for key, h in forms.items()
    }


def free(layers, data, v, price):
    sites = np.nonzero(data[0] == 1)[1].reshape(-1, 6)
    masks = [(sites[:, 2] == j) & (sites[:, 3] == j + 1) for j in range(11)]
    swaps, _ = e.projection()
    active = [(np.eye(5) + s - 1j * (np.eye(5) - s)) / 2 for s in swaps]
    gates = [e.m.gate(k, data, active) for k in range(11)]
    phase = np.exp(-1j * price / 108)[:, None, None]
    x = v.copy()
    out = {}
    for t in range(0, 81, 4):
        if t == 20:
            before_flag = x.copy()
        meet, odd = np.zeros((2, 6, 6), complex)
        for layer in layers:
            x *= phase
            for j in layer:
                if masks[j].any():
                    y = x[masks[j]]
                    meet += gram(y)
                    odd += gram((y - swaps[2] @ y) / 2)
                gates[j](x)
        out[str(t)] = record(dict(meeting=meet, odd=odd))
    return out, before_flag


def read(mounted=False):
    chart = e.m.route(12, mounted)
    data, spaces, ids = e.m.sector(12)
    v, price, _, _ = e.setup(data, spaces, ids)
    layers = chart["layers"]
    initial = record(rates(layers, data, v))
    series, x = free(layers, data, v, price)
    w = data[0]
    _, d = e.projection()
    mask = r.masks(w)["balanced_vacancy"] & (price > 12)
    y = np.zeros_like(v)
    y[mask] = d[None, :, None] * (d @ x[mask])[:, None, :]
    a = rates(layers, data, y)
    a["flag"] = gram(y)
    return dict(
        manifest=e.m.source(mounted)[0]["manifest_sha256"],
        **chart,
        limits=limits(),
        unit=10**9,
        start=initial,
        uninterrupted=series,
        flagged=record(a),
    )


if __name__ == "__main__":
    e.cli(read, __file__)
