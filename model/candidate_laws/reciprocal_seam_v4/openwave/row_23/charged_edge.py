"""Two real electric loops and a return calibration on the charged pair guide."""

import json
from pathlib import Path

import networkx as nx
import numpy as np
from scipy.linalg import expm, schur

from . import pair_kick as p

OUT = Path(__file__).with_suffix(".json")
BANDS = (0.000863, 0.023126)
PROFILES = (("odd", (5,)), ("even", (1, 9)))
M, REPEATS, DELAY = 65536, 18, 2048
CHARGE = 9


def apparatus():
    links = p.c.waves.wiring(False)
    source, pairs, _ = p.guide(links, 0)
    graph = nx.Graph(sorted(links))
    graph.remove_edges_from(p.EDGES)
    loops = {}
    for k in (1, 5, 9):
        u, v = p.EDGES[k]
        loops[str(k)] = [u] + nx.shortest_path(graph, v, u)
    flux = np.array(source.fluxes).T[[source.edges.index(e) for e in p.EDGES]]
    x = np.array([flux[5] / 3, (flux[1] - flux[9]) / 3 - 1])
    assert np.array_equal(np.unique(x), [-1, 0, 1])
    a, b = [expm(-1j * source._generator(layer)) for layer in source.layers]
    reflect = [pairs.index((11 - j, 11 - i)) for i, j in pairs]
    return source, b @ a, reflect, x, loops


def spectrum(f):
    t, u = schur(f, output="complex")
    w = -np.angle(np.diag(t)) % (2 * np.pi)
    order = np.argsort(w)
    return w[order], u[:, order]


def window(d):
    """n = 1 plus REPEATS independent uniform delays from 0 through M-1."""
    a = (d + np.pi) % (2 * np.pi) - np.pi
    b = np.sinc(M * a / (2 * np.pi)) / np.sinc(a / (2 * np.pi))
    return b**REPEATS * np.exp(1j * (1 + REPEATS * (M - 1) / 2) * a)


def encode(y):
    return np.stack((y.real, y.imag), axis=-1).tolist()


def decode(row):
    a = np.array(row)
    return a[..., 0] + 1j * a[..., 1]


def filtered(f, w, u, x, centre, multiplier=1.0):
    """Sum the random-delay law without truncating it or selecting successful trials."""
    gap = w[None, :] - w[:, None]
    obs = u.conj().T @ (x[:, None] * u)
    filt = window(gap - centre) * obs.T / len(x)
    power = [np.sum(filt * obs * np.exp(1j * m * gap)) for m in (0, DELAY)]
    turn = np.linalg.matrix_power(f, DELAY)
    signs = np.array([(z * turn + (z * turn).conj().T) / 2 for z in (1, 1j)])
    diff = x[:, None] - x
    rows = []
    for dose in [CHARGE, 2 * CHARGE]:
        # Half-difference of opposite circulations. Each paired off-guide
        # return has a placement-independent phase which drops out here.
        signal = -1j * np.sin(6 * dose / 108 * multiplier * diff) * signs
        rows.append(
            [
                np.sum((u.conj().T @ (signal * mask) @ u) * filt, axis=(1, 2))
                for mask in [1, abs(diff) == 2]
            ]
        )
    return dict(returns=encode(np.array(power)), driven=encode(np.array(rows)))


def invert(panel, centre):
    base, later = decode(panel["returns"])
    raw, double = decode(panel["driven"]).transpose(1, 0, 2)
    single = raw - double
    den = np.linalg.norm(single[0])
    if min(den, abs(base), abs(later - base)) < 1e-6:
        raise ValueError("unresolved")
    angle = np.arccos(np.linalg.norm(single[1]) / (2 * den))
    omega = centre + np.angle(later / base * np.exp(-1j * centre * DELAY)) / DELAY
    target = abs(later - base)

    def response(theta):
        return np.linalg.norm(
            single[0] / np.sin(theta) + 2 * double[0] / np.sin(2 * theta)
        )

    return dict(
        recovered_frequency=float(omega),
        recovered_coefficient=float(angle / (6 * CHARGE)),
        predicted_norm=float(target),
        held_norm=float(response(0.5)),
        recovered_norm=float(response(angle)),
    )


def read():
    _, f, mirror, profiles, loops = apparatus()
    w, u = spectrum(f)
    parity = np.diag(u.conj().T @ u[mirror]).real.round().astype(int)
    gaps = np.angle(np.exp(1j * (w[None, :] - w[:, None])))
    output = {}
    for j, (name, _) in enumerate(PROFILES):
        x, omega = profiles[j], BANDS[j]
        trials = [filtered(f, w, u, x, band) for band in BANDS]
        a, b = np.unravel_index(np.argmin(abs(gaps - omega)), gaps.shape)
        control = filtered(f, w, u, x, omega, multiplier=1.25)
        output[name] = dict(
            line=[int(a), int(b)],
            parities=[int(parity[a]), int(parity[b])],
            model_angle=float(gaps[a, b]),
            measured=trials,
            estimate=invert(trials[j], omega),
            higher_pulse=control,
            higher_estimate=invert(control, omega),
        )
    return dict(
        manifest_sha256=p.c.waves.step.PIN,
        holders=p.PATH,
        circuits=loops,
        centres=BANDS,
        corner_delay=DELAY,
        profiles=output,
    )


if __name__ == "__main__":
    print(json.dumps(read(), indent=2, allow_nan=False))
