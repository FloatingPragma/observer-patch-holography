"""Read the connected cost of unlike charges without applying a circulation."""

from collections import defaultdict
from hashlib import sha256
from itertools import permutations
import json
from pathlib import Path

import numpy as np
from scipy.linalg import expm, schur

from ..threshold_readout import pair_vertex as pair

OUT = Path(__file__).with_suffix(".json")
N = 12
PAIRS = list(permutations(range(N), 2))
X, Y = np.array(PAIRS).T
LAYERS = ((2, 6, 10), (1, 3, 5, 7, 9))
REF = 0  # (0,1) waits through the first count.
UNIT = 10**10


def blocks():
    group = defaultdict(list)
    for index, (x, y) in enumerate(PAIRS):
        group[tuple(j - (j - 1 in LAYERS[0]) for j in (x, y))].append(index)
    return list(group.values())


def training(block):
    # 22 directed neighbours, one connecting pair and nine crossing tests.
    return any(
        abs(x - y) == 1 or (x, y) == (0, 2) or x - y == 3
        for x, y in (PAIRS[k] for k in block)
    )


def probe(u):
    """One count. Positive and negative port frequencies per original launch."""
    assert abs(abs(u[REF, REF]) - 1) < 1e-12
    for block in blocks()[1:]:
        for j, source in enumerate(block):
            for target in block[: j + 1]:
                row = []
                for z in (1, -1j):
                    wave = (u[:, REF] + z * u[:, source]) / np.sqrt(2)
                    row.extend(
                        abs(wave[REF] + sign * wave[target]) ** 2 / 2
                        for sign in (1, -1)
                    )
                yield row


def infer(ports, short=False):
    """Relative price per word, and the exchange on the 2–3 encounter."""
    a, b, c, d = np.asarray(ports).T / UNIT
    entries = iter(a - b + 1j * (c - d))
    h = np.zeros((len(PAIRS), len(PAIRS)))
    for block in blocks()[1:]:
        if short and not training(block):
            h[block, :] = np.nan
            continue
        u = np.empty((len(block), len(block)), complex)
        for j in range(len(block)):
            for i in range(j + 1):
                u[i, j] = u[j, i] = next(entries)
        left, _, right = np.linalg.svd(u)
        t, q = schur(1j * left @ right, output="complex")
        angles = np.pi / 2 - np.angle(np.diag(t))
        assert min(angles) > -0.5 and max(angles) < 4
        h[np.ix_(block, block)] = ((q * angles) @ q.conj().T).real
    assert next(entries, None) is None
    price = np.zeros((N, N))
    price[X, Y] = h.sum(axis=1)
    return price, -h[PAIRS.index((2, 3)), PAIRS.index((3, 2))]


def reconstruct(w):
    """Fit cut prices and arbitrary single-particle terms from short separations."""
    slope = np.zeros(N - 1)
    for j in range(1, N - 2):
        slope[j] = (w[j, j + 1] + w[j + 2, j - 1] - w[j, j - 1] - w[j + 2, j + 1]) / 2
    route = np.r_[0, np.cumsum(slope)]
    i, j = np.indices(w.shape)
    link = route[np.maximum(i, j)] - route[np.minimum(i, j)]
    rest = w - link
    # A spanning tree of the two address sets. Fix the additive convention.
    u, v = np.zeros(N), np.zeros(N)
    v[1], v[2] = rest[0, 1], rest[0, 2]
    u[1] = rest[1, 2] - v[2]
    v[0] = rest[1, 0] - u[1]
    for k in range(2, N):
        u[k] = rest[k, k - 1] - v[k - 1]
        v[k] = rest[k - 1, k] - u[k - 1]
    return slope[1:-1], link + u[:, None] + v


def vertex(w):
    """Between two finite pitch modes with opposite momentum changes."""
    bins = np.pi * np.arange(1, 4) / 3
    i, j = np.indices((6, 6))
    kernel = (2 / np.sin(bins / 2) ** 2 - 1) / 6
    return (
        np.array([-np.mean(w[::2, 1::2] * np.cos(k * (i - j))) for k in bins]) / kernel
    )


def matching(layer, price, g):
    h = np.diag(price[X, Y])
    for site in layer:
        p = np.arange(N)
        p[site], p[site + 1] = site + 1, site
        order = [PAIRS.index((p[x], p[y])) for x, y in PAIRS]
        h += g * (np.eye(len(order)) - np.eye(len(order))[order])
    return h


def detector(gates):
    """Launch zero pitches. Resolve opposite transfers after two counts."""
    keep = (X % 2 == 0) & (Y % 2 == 1)
    wave = keep.astype(float) / 6
    for u in gates:
        wave = u @ wave
    amps = pair.modes(6).conj().reshape(3, 36) @ wave[keep]
    return np.r_[abs(amps) ** 2, 1 - np.sum(abs(wave[keep]) ** 2)]


def ruler():
    """Separate no-flight copies. Compare adjacent cells with a reversible shift."""
    for mode in (np.ones((6, 6)) / 6, *pair.modes(6)):
        row = []
        for mark in (mode, mode.T):
            for phase in (1, -1j):
                # Random even/odd matching. Unpaired endpoints get a fair coin.
                bright = np.sum(abs(mark[:-1] + phase * mark[1:]) ** 2) / 4
                row.append(bright + np.sum(abs(mark[[0, -1]]) ** 2) / 4)
        yield row


def pack(x):
    return np.rint(np.asarray(x) * UNIT).astype(int).tolist()


def experiment(h):
    gates = [expm(-1j * step) for step in h]
    ports = pack(list(probe(gates[0])))
    selected = []
    for block in blocks()[1:]:
        selected.extend([training(block)] * (len(block) * (len(block) + 1) // 2))
    short, g = infer(np.asarray(ports)[selected], short=True)
    slopes, fitted = reconstruct(short)
    forecast = detector([expm(-1j * matching(layer, fitted, g)) for layer in LAYERS])
    w, _ = infer(ports)
    return dict(
        ports=ports,
        exchange=pack(g),
        cuts=pack(slopes),
        corrected=pack(vertex(w)),
        max_residual=pack(max(abs((fitted - w)[X, Y]))),
        forecast=pack(forecast),
        observed=pack(detector(gates)),
    )


def read():
    sector, ids, distance, chart = pair.setup()
    idx = ids[X, Y]
    assert np.array_equal(distance[idx], abs(X - Y))
    h = [sector._generator(layer)[np.ix_(idx, idx)] for layer in sector.layers[:2]]
    # External writes contribute a common phase. The controls change only
    # the disclosed terms. No applied step in the registered comparison.
    nuisance = np.diag(0.12 * np.sin(X + 1) + 0.09 * np.cos(2 * Y))
    shifted = [
        step + nuisance - 0.1 * (step - np.diag(sector.electric[idx])) for step in h
    ]
    hidden = [step + np.diag(0.08 * (abs(X - Y) == 7)) for step in h]
    return dict(
        chart=chart,
        previous_sha256=sha256(
            Path(pair.__file__).with_suffix(".json").read_bytes()
        ).hexdigest(),
        unit=UNIT,
        pitch_ports=pack(list(ruler())),
        registered=experiment(h),
        nuisance=experiment(shifted),
        seven=experiment(hidden),
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(read(), separators=(",", ":")) + "\n")
