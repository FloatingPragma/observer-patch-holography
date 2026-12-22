"""Predict close 1 and ring read 2 using only delivered first contacts."""

import json
import numpy as np
from ...chime import sphere
from ...unison_loom import reader
from ...unison_reply import packet
from . import acquire

EPS = 1e-11


def first(arm):
    i, t, h = arm
    if i["passes"] != len(h) or len(h) < 2 or i["stop_flags"][:2] != [3, 3]:
        raise ValueError("expected a second active write")
    w = sphere._codes(i)[:, :3].astype(int)
    a, b, c, d = (w // j % 3 for j in (27, 9, 3, 1))
    loads = np.ones(20, int)
    loads[0], loads[12] = 0, 2
    np.testing.assert_array_equal(i["initial_loads"], loads)
    np.testing.assert_array_equal(a[:, 0], loads)
    np.testing.assert_array_equal(a[:, 1:], c[:, :-1])
    np.testing.assert_array_equal(c[:, -1], loads)
    np.testing.assert_array_equal(a + b, c + d)
    np.testing.assert_array_equal(t["lab"][0], i["partners"])
    chart = reader.layout(i)
    gains = []
    for x, y in chart.pair:
        u, v = list(t["lab"][0, x]).index(y), list(t["lab"][0, y]).index(x)
        if w[y, v] != 27 * b[x, u] + 9 * a[x, u] + 3 * d[x, u] + c[x, u]:
            raise ValueError("contact disagreement")
        gains.append(c[x, u] - a[x, u])
    angles = (t["lo"][0] - t["hi"][0]) / np.sqrt(12)
    np.testing.assert_allclose(abs(angles), 2 * np.pi, rtol=0, atol=EPS)
    return chart, w, np.array(gains)


def rings(chart, gains):
    """After full turns, each drift is central. Use signed sums on each ring."""
    z = np.zeros(12, int)
    for corners, edges, reverse in chart.rings:
        z[corners] = (gains[edges] * np.where(reverse, -1, 1)).sum(axis=1)
    triplet = 3 * (np.exp(1j * z / 9) - 1)
    doublet = 2 * (np.exp(-1j * z / 6) - 1)
    return z, np.column_stack((triplet.real, triplet.imag, doublet.real, doublet.imag))


def compare(blocked, circuit):
    base, u, g = blocked
    info, t, h = circuit
    _, ref, zero = first(blocked)
    mesh, words, gains = first(circuit)
    for name in ("initial_loads", "neighbors", "ballots", "faces", "partners"):
        if base[name] != info[name]:
            raise ValueError("changed " + name)
    x, y = mesh.pair.T
    (launch,) = np.flatnonzero((x == 0) & (y == 1))
    np.testing.assert_array_equal(u["hi"][0], t["hi"][0])
    np.testing.assert_array_equal(np.flatnonzero(t["lo"][0] != u["lo"][0]), [launch])
    if not (u["lo"][0, launch] < u["hi"][0, launch] < t["lo"][0, launch]):
        raise ValueError("wrong switch")
    np.testing.assert_array_equal(zero, np.zeros(30))
    np.testing.assert_array_equal(np.flatnonzero(g[0]), [])
    np.testing.assert_array_equal(np.flatnonzero(h[0]), [1, 2, 3, 4])
    np.testing.assert_array_equal(words[0], [12, 28, 10])
    # At each intermediate home the vacancy arrives before it leaves.
    np.testing.assert_array_equal(words[1:5], [[28, 12, 40]] * 4)
    if abs(gains).sum() != 5 or 0 not in info["faces"][0]:
        raise ValueError("wrong path")
    z, expected = rings(mesh, gains)
    if z[0] != 5:
        raise ValueError("wrong orientation")
    np.testing.assert_allclose(t["rate"][0], u["rate"][0], atol=EPS, rtol=0)
    electric = t["close"][0] - u["close"][0]
    loop = t["rate"][1] - u["rate"][1]
    np.testing.assert_allclose(electric, gains, rtol=0, atol=EPS)
    np.testing.assert_allclose(loop, expected, rtol=0, atol=EPS)

    def potential(shifts):
        return float(-6 / 25 * shifts[:, [0, 2]].sum())

    work = float(gains @ gains / 12)
    return dict(
        writes=[len(g), len(h)],
        loads=info["initial_loads"],
        words_at_0=[ref[0].tolist(), words[0].tolist()],
        transfers=[
            [int(x[j]), int(y[j]), int(gains[j])] for j in np.flatnonzero(gains)
        ],
        first_active_signs=h[0].tolist(),
        electric_at_0=electric[x == 0].tolist(),
        circulation=z.tolist(),
        ring_0=loop[0].tolist(),
        max_electric_error=float(abs(electric - gains).max()),
        max_loop_error=float(abs(loop - expected).max()),
        source_first=work,
        kinetic_from_meters=float(electric @ electric / 12),
        potential=potential(expected),
        potential_from_meters=potential(loop),
        field=work + potential(expected),
    )


def report():
    arms = dict(acquire.load())
    return dict(
        receipt=packet.digest(acquire.BOOK), **compare(arms["blocked"], arms["circuit"])
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=1, allow_nan=False))
