"""Make the clock ratios from separate coherent readings, including phase wraps."""

from fractions import Fraction as F
from itertools import pairwise
import numpy as np
from ...row_04.quantum_flight.launch import complete
from ...row_13.uniform_release.measure import columns, opening_tree


def pulse(f, graph, q, read):
    pre = read("gradient_release/impulses.json")
    post = read("uniform_release/word.json")
    start = np.zeros(80)
    start[[0, 9]] = -3
    start[[3, 16, 7, 8, 6, 11]] = 1
    path = columns(graph, opening_tree(graph), range(80))
    path = path[:, [sorted(graph.edges).index(e) for e in f.edges]]
    released = np.zeros((len(q), 26), complex)
    for t in range(-10, 11):
        kick = np.zeros((len(q), 105))
        if t <= 0:
            kick -= start[pre["sites"]] @ np.array(pre["impulses"][-t]) @ f.c.T
        if t == 0:
            kick += (q - start) @ path
        if t >= 0:
            kick += q[:, post["addresses"]] @ np.array(post["post"][t]) @ f.c.T
        released += kick @ f.write.T
        if t != 10:
            released *= f.phase
    return released


def compare(g, standards, r, rows, read):
    f, _ = complete()
    inc = np.array([[int(i == u) - int(i == v) for u, v in f.edges] for i in range(80)])
    inverse = np.linalg.pinv(inc)

    def work(q):
        return ((q @ inverse.T) ** 2).sum(axis=-1) / 18

    def scalar(a, b):
        return (a.conj() * b).sum(axis=-1)

    def phase(a, b):
        return np.exp(1j * scalar(a, b).imag)

    def overlap(a, b):
        return phase(a, b) * np.exp(-(abs(a - b) ** 2).sum(axis=-1) / 2)

    sites = r["sites"]
    x = np.array([n for _, _, _, n, _ in rows], float) @ np.eye(80)[sites]
    y = np.array([p for _, _, _, _, p in rows], float) @ np.eye(80)[sites]
    h = work(x) - work(y)
    a, b = np.split(pulse(f, g, np.vstack((x, y)), read), 2)
    t = b - a

    def clock(wait):
        z = a * f.phase ** (10 + wait)
        u = b * f.phase ** (10 + wait)
        return phase(z, t) * overlap(u, z + t) * np.exp(-1j * h * wait / 6)

    z0, z1 = clock(0), clock(1)
    assert min(abs(z0).min(), abs(z1).min()) >= r["min_overlap_ppb"] * 1e-9
    measured = []
    for datum in standards:
        i, j = datum["link"]
        q = np.zeros(80)
        q[i] = -3
        q[[12, 19, 45]] = 1
        shift = np.zeros(105)
        shift[f.edges.index(tuple(sorted((i, j))))] = 3 if i < j else -3
        u = f.write @ shift
        rate = work(q + inc @ shift) - work(q)
        reading = overlap(u, f.phase * u) * np.exp(-1j * rate / 6)
        price = float(F(datum["price"]))
        assert abs(np.angle(reading) + price / 6) < 1e-12
        measured.append(reading)
        datum.update(
            cos_plus=round(float(1 + reading.real) / 2, 11),
            sin_plus=round(float(1 + reading.imag) / 2, 11),
        )
    output = {}
    for name, V in [
        ("reference", np.zeros(80)),
        ("one_site", np.eye(80)[7] * 0.18),
        ("wrapped", np.arange(80) ** 2 * 0.8125),
    ]:
        correction = {}
        for datum, reading in zip(standards, measured, strict=True):
            i, j = datum["link"]
            z = reading * np.exp(1j * (float(F(datum["price"])) - V[i] + V[j]) / 6)
            correction[i, j] = z / abs(z)
            correction[j, i] = np.conj(correction[i, j])
        raw = z1 / z0 * np.exp(-1j * ((x - y) @ V) / 18)
        fixed = raw * np.array(
            [
                np.prod([correction[edge] for edge in pairwise(r["paths"][str(i)])])
                for _, _, i, _, _ in rows
            ]
        )
        bills = -6 * np.angle(fixed)
        assert max(abs(bills - h)) < r["mode_bias_upper"] * 1e-12
        output[name] = dict(
            raw_mean=round(float((-6 * np.angle(raw)).mean()), 11),
            corrected_mean=round(float(bills.mean()), 11),
            largest_error=round(float(max(abs(bills - h))), 11),
        )
    # A pair-specific clock term that evades all nine single-birth calibrations.
    # On their launch arms at most one of 6 and 7 carries any charge.
    for i, j in (s["link"] for s in standards):
        for lower in (i, j):
            sharp = np.zeros(80)
            sharp[[12, 19, 45]] = 1
            sharp[lower] = -3
            assert sharp[6] * sharp[7] == 0
    delta = 0.02 * (x[:, 6] * x[:, 7] - y[:, 6] * y[:, 7])
    shifted = -6 * np.angle(z1 / z0 * np.exp(-1j * delta / 6))
    assert abs(shifted.mean() - h.mean()) > 0.01
    output["pair_control"] = round(float(shifted.mean()), 11)
    return output
